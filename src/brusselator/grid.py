"""Grid initialization and field statistics."""

from __future__ import annotations

import numpy as np

from brusselator.model import diagnose
from brusselator.parameters import Parameters


def initialize_fields(parameters: Parameters) -> tuple[np.ndarray, np.ndarray]:
    size = parameters.grid_size
    x = np.zeros((size, size), dtype=float)
    y = np.zeros((size, size), dtype=float)
    if not parameters.initialize:
        return x, y

    if not parameters.kinetics:
        cmax = 10.0
        _fill_basic_range(x, y, size, 0.7, 0.9, 0.5, 0.7, 0.0, cmax)
        _fill_basic_range(x, y, size, 0.1, 0.3, 0.2, 0.4, cmax, 0.0)
        return x, y

    diagnosis = diagnose(parameters)
    if not parameters.diffusion:
        x[:, :] = 1.5 * diagnosis.xss
        y[:, :] = diagnosis.yss
        return x, y

    x[:, :] = diagnosis.xss
    y[:, :] = diagnosis.yss
    rng = np.random.default_rng(parameters.seed)
    draws = int(0.2 * size * size)
    for _ in range(draws):
        i = int(rng.integers(0, size))
        j = int(rng.integers(0, size))
        x[i, j] = 1.5 * diagnosis.xss
    return x, y


def _fill_basic_range(
    x: np.ndarray,
    y: np.ndarray,
    size: int,
    i0: float,
    i1: float,
    j0: float,
    j1: float,
    x_value: float,
    y_value: float,
) -> None:
    # BASIC loops are 1-based and inclusive of the fractional endpoints' integer steps.
    i_start = max(1, int(np.ceil(size * i0)))
    i_stop = min(size, int(np.floor(size * i1)))
    j_start = max(1, int(np.ceil(size * j0)))
    j_stop = min(size, int(np.floor(size * j1)))
    for i in range(i_start, i_stop + 1):
        for j in range(j_start, j_stop + 1):
            x[i - 1, j - 1] = x_value
            y[i - 1, j - 1] = y_value


def field_stats(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    return {
        "x_min": float(np.min(x)),
        "x_max": float(np.max(x)),
        "y_min": float(np.min(y)),
        "y_max": float(np.max(y)),
        "x_mean": float(np.mean(x)),
        "y_mean": float(np.mean(y)),
    }
