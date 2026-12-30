"""Homogeneous trajectory integration."""

from __future__ import annotations

from dataclasses import dataclass, field

from brusselator.model import diagnose, kinetics
from brusselator.parameters import Parameters
from brusselator.timestep import TRAJECTORY_TOLERANCE, min_time, proposed_dt


def _sgn(value: float) -> int:
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


@dataclass
class Trajectory:
    parameters: Parameters
    x: float
    y: float
    time: float = 0.0
    iteration: int = 0
    dt: float = 0.0
    period_count: int = -1
    period: float = 0.0
    last_peak_time: float = 0.0
    old_sign_dy: int = 0
    stop_reason: str | None = None
    xs: list[float] = field(default_factory=list)
    ys: list[float] = field(default_factory=list)
    ts: list[float] = field(default_factory=list)
    xss: float = 0.0
    yss: float = 0.0
    cmax: float = 1.0
    tmax: float = 1.0
    x_max: float = 0.0
    y_max: float = 0.0

    @classmethod
    def create(
        cls,
        parameters: Parameters,
        x: float | None = None,
        y: float | None = None,
    ) -> Trajectory:
        diagnosis = diagnose(parameters)
        cmax = 2 * int(diagnosis.xss + diagnosis.yss + 1)
        if diagnosis.xss < diagnosis.yss:
            cmax = 2.5 * int(diagnosis.xss + diagnosis.yss + 2)
        start_x = diagnosis.xss - 0.1 * diagnosis.xss if x is None else x
        start_y = diagnosis.yss - 0.1 * diagnosis.yss if y is None else y
        traj = cls(
            parameters=parameters,
            x=start_x,
            y=start_y,
            xss=diagnosis.xss,
            yss=diagnosis.yss,
            cmax=cmax,
            tmax=10.0 * int(diagnosis.yss / diagnosis.xss + 1),
            x_max=0.01 * diagnosis.xss,
            y_max=0.01 * diagnosis.yss,
        )
        traj._record()
        return traj

    def step(self) -> None:
        if self.stop_reason:
            return
        characteristic = min_time(self.parameters, self.x, self.y, stage="traj")
        self.dt = proposed_dt(characteristic.tmin, TRAJECTORY_TOLERANCE)
        rate_x, rate_y = kinetics(self.parameters, self.x, self.y)
        idx = self.dt * rate_x
        idy = self.dt * rate_y
        self.x += idx
        self.y += idy
        self.time += self.dt
        self.iteration += 1
        self.x_max = max(self.x_max, self.x)
        self.y_max = max(self.y_max, self.y)
        sign_dy = _sgn(idy)
        if self.old_sign_dy > sign_dy:
            if self.period_count == -1:
                self.period_count = 0
                self.last_peak_time = self.time
            elif self.period_count < 11:
                self.period_count += 1
                self.period = self.time - self.last_peak_time
                self.last_peak_time = self.time
        self.old_sign_dy = sign_dy
        self._record()
        self._check_stop()

    def _record(self) -> None:
        self.xs.append(self.x)
        self.ys.append(self.y)
        self.ts.append(self.time)

    def _check_stop(self) -> None:
        if self.xss != 0 and abs((self.x - self.xss) / self.xss) < 0.001:
            y_close = self.yss == 0 or abs((self.y - self.yss) / self.yss) < 0.001
            if y_close:
                self.stop_reason = "SS"
                return
        if self.period_count == 5:
            self.stop_reason = "4per"
            return
        if self.x > 2 * self.cmax or self.y > 2 * self.cmax:
            self.stop_reason = "Extr"
            return
        if self.time > 5 * self.tmax:
            self.stop_reason = "tmax"

    def run(self, max_steps: int = 100_000) -> None:
        while self.stop_reason is None and self.iteration < max_steps:
            self.step()
        if self.stop_reason is None:
            self.stop_reason = "max_steps"
