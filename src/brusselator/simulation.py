"""Main-grid stepper with snapshot retry."""

from __future__ import annotations

import threading
from dataclasses import dataclass, field

import numpy as np

from brusselator.diffusion import apply_diffusion_at_cell, max_neighbor_gradients
from brusselator.grid import field_stats, initialize_fields
from brusselator.model import ParameterError, diagnose, kinetics
from brusselator.parameters import Parameters
from brusselator.timestep import (
    DT_FLOOR,
    MAIN_TOLERANCE,
    MAX_HALVINGS,
    min_time,
    proposed_dt,
)


class StepError(RuntimeError):
    """Raised when a grid step cannot be accepted."""


@dataclass
class GridSimulation:
    parameters: Parameters
    x: np.ndarray
    y: np.ndarray
    time: float = 0.0
    iteration: int = 0
    dt: float = 0.0
    old_gx_max: float = 1.0
    old_gy_max: float = 1.0
    previous_x_max: float = 0.0
    previous_y_max: float = 0.0
    fastest_step: str = ""
    stop_reason: str | None = None
    history: list[dict[str, float]] = field(default_factory=list)
    lock: threading.Lock = field(default_factory=threading.Lock, repr=False, compare=False)

    @classmethod
    def create(cls, parameters: Parameters) -> GridSimulation:
        x, y = initialize_fields(parameters)
        stats = field_stats(x, y)
        gx = stats["x_max"] - stats["x_min"]
        gy = stats["y_max"] - stats["y_min"]
        sim = cls(
            parameters=parameters,
            x=x,
            y=y,
            old_gx_max=gx if gx != 0 else 1.0,
            old_gy_max=gy if gy != 0 else 1.0,
            previous_x_max=stats["x_max"],
            previous_y_max=stats["y_max"],
        )
        sim._record_history()
        return sim

    def step(self) -> None:
        if self.stop_reason:
            return
        with self.lock:
            self._step_locked()

    def _step_locked(self) -> None:
        characteristic = min_time(
            self.parameters,
            self.previous_x_max,
            self.previous_y_max,
            stage="main",
        )
        self.fastest_step = characteristic.label
        dt = proposed_dt(characteristic.tmin, MAIN_TOLERANCE)
        snapshot_x = self.x.copy()
        snapshot_y = self.y.copy()
        halvings = 0
        while True:
            self.x[:, :] = snapshot_x
            self.y[:, :] = snapshot_y
            accepted, reason = self._try_step(dt)
            if accepted:
                self.dt = dt
                self.time += dt
                self.iteration += 1
                stats = field_stats(self.x, self.y)
                self.previous_x_max = stats["x_max"]
                self.previous_y_max = stats["y_max"]
                gx, gy = max_neighbor_gradients(self.x, self.y, self.parameters.torus)
                self.old_gx_max = gx if gx != 0 else self.old_gx_max
                self.old_gy_max = gy if gy != 0 else self.old_gy_max
                self._record_history()
                return
            halvings += 1
            dt /= 2.0
            if halvings > MAX_HALVINGS or dt < DT_FLOOR:
                self.x[:, :] = snapshot_x
                self.y[:, :] = snapshot_y
                raise StepError(f"Step rejected after {halvings} retries ({reason})")

    def _try_step(self, dt: float) -> tuple[bool, str]:
        n_i, n_j = self.x.shape
        for i in range(n_i):
            for j in range(n_j):
                loaded_x = float(self.x[i, j])
                loaded_y = float(self.y[i, j])
                center_x = loaded_x
                center_y = loaded_y
                idx = 0.0
                idy = 0.0
                if self.parameters.diffusion:
                    center_x, center_y, _, _, error = apply_diffusion_at_cell(
                        self.x,
                        self.y,
                        i,
                        j,
                        self.parameters,
                        dt,
                        self.old_gx_max,
                        self.old_gy_max,
                        MAIN_TOLERANCE,
                    )
                    if error:
                        return False, error
                if self.parameters.kinetics:
                    rate_x, rate_y = kinetics(self.parameters, loaded_x, loaded_y)
                    idx = dt * rate_x
                    idy = dt * rate_y
                    if abs(idx) > loaded_x * MAIN_TOLERANCE:
                        return False, "kin X"
                    if abs(idy) > loaded_y * MAIN_TOLERANCE:
                        return False, "kin Y"
                    center_x += idx
                    center_y += idy
                elif self.parameters.diffusion:
                    # Kinetics-off path still writes the post-diffusion center.
                    pass
                else:
                    raise ParameterError("Static state, nothing occurs")
                self.x[i, j] = center_x
                self.y[i, j] = center_y
                if center_x < 0 or center_y < 0:
                    return False, "negative concentration"
        return True, ""

    def _record_history(self) -> None:
        stats = field_stats(self.x, self.y)
        probe_x, probe_y = self.probe_values()
        self.history.append(
            {
                "t": self.time,
                "x": probe_x,
                "y": probe_y,
                **stats,
            }
        )

    def probe_values(self) -> tuple[float, float]:
        if self.parameters.average_display:
            return float(np.mean(self.x)), float(np.mean(self.y))
        mid = self.x.shape[0] // 2
        return float(self.x[mid, mid]), float(self.y[mid, mid])

    def cell_concentrations(self, i: int, j: int) -> tuple[float, float]:
        with self.lock:
            self._check_cell(i, j)
            return float(self.x[i, j]), float(self.y[i, j])

    def set_cell_concentration(self, i: int, j: int, species: str, value: float) -> None:
        if value < 0:
            raise ParameterError("Concentration cannot be negative")
        if species not in {"x", "y"}:
            raise ParameterError("Species must be X or Y")
        with self.lock:
            self._check_cell(i, j)
            if species == "x":
                self.x[i, j] = value
            else:
                self.y[i, j] = value
            stats = field_stats(self.x, self.y)
            self.previous_x_max = stats["x_max"]
            self.previous_y_max = stats["y_max"]
            gx, gy = max_neighbor_gradients(self.x, self.y, self.parameters.torus)
            self.old_gx_max = gx if gx != 0 else self.old_gx_max
            self.old_gy_max = gy if gy != 0 else self.old_gy_max

    def _check_cell(self, i: int, j: int) -> None:
        n_i, n_j = self.x.shape
        if not (0 <= i < n_i and 0 <= j < n_j):
            raise ParameterError("Cell is outside the grid")

    def maybe_stop(self, period: float = 0.0) -> None:
        diagnosis_tmax = 40.0
        if self.parameters.kinetics:
            diagnosis = diagnose(self.parameters)
            diagnosis_tmax = 10.0 * int(diagnosis.yss / diagnosis.xss + 1)
        rounded = 40.0 * int(0.25 * period + 1)
        tmax = max(diagnosis_tmax, rounded)
        if self.time > 9.0 * tmax:
            self.stop_reason = "tmax"
