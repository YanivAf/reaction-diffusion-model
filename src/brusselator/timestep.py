"""Adaptive timestep from characteristic reaction and diffusion times."""

from __future__ import annotations

from dataclasses import dataclass

from brusselator.model import ParameterError
from brusselator.parameters import Parameters

DIAG_FACTOR = 0.0
MAIN_TOLERANCE = 0.2
TRAJECTORY_TOLERANCE = 0.1
MAX_HALVINGS = 20
DT_FLOOR = 1e-12


@dataclass(frozen=True)
class CharacteristicTime:
    tmin: float
    label: str


def _consider(current: CharacteristicTime, tau: float, label: str) -> CharacteristicTime:
    if tau < current.tmin:
        return CharacteristicTime(tau, label)
    return current


def min_time(
    parameters: Parameters,
    x0: float,
    y0: float,
    *,
    stage: str,
) -> CharacteristicTime:
    current = CharacteristicTime(100.0, "")
    if parameters.kinetics:
        if parameters.k2 > 0 and parameters.B > 0:
            current = _consider(current, 1.0 / parameters.k2 / parameters.B, "2 (X)")
        if parameters.k3 > 0 and x0 > 0:
            current = _consider(current, 1.0 / parameters.k3 / x0 / x0, "3 (Y)")
        if parameters.k4 > 0:
            current = _consider(current, 1.0 / parameters.k4, "4 (X)")
    if parameters.diffusion and stage == "main":
        neighbor_weight = 4.0 * (1.0 + DIAG_FACTOR)
        if parameters.Dx > 0:
            current = _consider(current, 1.0 / parameters.Dx / neighbor_weight, "dif X")
        if parameters.Dy > 0:
            current = _consider(current, 1.0 / parameters.Dy / neighbor_weight, "dif Y")
    if current.label == "" or current.tmin <= 0 or current.tmin >= 100.0:
        raise ParameterError("No finite characteristic time is available for this step")
    return current


def proposed_dt(tmin: float, tolerance: float) -> float:
    dt = tolerance * tmin
    if dt < DT_FLOOR:
        raise ParameterError("Proposed dt is below the floor")
    return dt
