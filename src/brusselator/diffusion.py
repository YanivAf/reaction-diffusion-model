"""Sequential 4-neighbor diffusion matching the BASIC scan order."""

from __future__ import annotations

import numpy as np

from brusselator.parameters import Parameters

# Cardinal neighbors only. Diagonals stay off, as diagfac = 0 in the BASIC lab.
CARDINAL_OFFSETS = ((-1, 0), (1, 0), (0, -1), (0, 1))


def neighbor_index(index: int, delta: int, size: int, torus: bool) -> int:
    neighbor = index + delta
    if 0 <= neighbor < size:
        return neighbor
    if torus:
        return neighbor % size
    return index


def apply_diffusion_at_cell(
    x: np.ndarray,
    y: np.ndarray,
    i: int,
    j: int,
    parameters: Parameters,
    dt: float,
    old_gx_max: float,
    old_gy_max: float,
    tolerance: float,
) -> tuple[float, float, float, float, str | None]:
    """Analyze and, if accepted, apply diffusion for one cell.

    Returns post-diffusion center values, flux sums, and an error label.
    Neighbor writes happen immediately, in scan order.
    """

    n_i, n_j = x.shape
    center_x = float(x[i, j])
    center_y = float(y[i, j])
    dtx = dt * parameters.Dx
    dty = dt * parameters.Dy
    flux_x = 0.0
    flux_y = 0.0
    neighbor_fluxes: list[tuple[int, int, float, float, float, float]] = []

    for di, dj in CARDINAL_OFFSETS:
        p = neighbor_index(i, di, n_i, parameters.torus)
        q = neighbor_index(j, dj, n_j, parameters.torus)
        neighbor_x = float(x[p, q])
        neighbor_y = float(y[p, q])
        ddx = dtx * (neighbor_x - center_x)
        ddy = dty * (neighbor_y - center_y)
        flux_x += ddx
        flux_y += ddy
        neighbor_fluxes.append((p, q, neighbor_x, neighbor_y, ddx, ddy))

    if abs(flux_x) > abs(old_gx_max) * tolerance:
        return center_x, center_y, flux_x, flux_y, "dif X"
    if abs(flux_y) > abs(old_gy_max) * tolerance:
        return center_x, center_y, flux_x, flux_y, "dif Y"

    for p, q, neighbor_x, neighbor_y, ddx, ddy in neighbor_fluxes:
        x[p, q] = neighbor_x - ddx
        y[p, q] = neighbor_y - ddy

    return center_x + flux_x, center_y + flux_y, flux_x, flux_y, None


def max_neighbor_gradients(x: np.ndarray, y: np.ndarray, torus: bool) -> tuple[float, float]:
    n_i, n_j = x.shape
    gx_max = 0.0
    gy_max = 0.0
    for i in range(n_i):
        for j in range(n_j):
            for di, dj in CARDINAL_OFFSETS:
                p = neighbor_index(i, di, n_i, torus)
                q = neighbor_index(j, dj, n_j, torus)
                gx_max = max(gx_max, abs(float(x[p, q] - x[i, j])))
                gy_max = max(gy_max, abs(float(y[p, q] - y[i, j])))
    return gx_max, gy_max
