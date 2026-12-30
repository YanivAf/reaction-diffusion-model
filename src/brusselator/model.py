"""Brusselator kinetics, steady state, and stability diagnosis."""

from __future__ import annotations

import math
from dataclasses import dataclass

from brusselator.parameters import Parameters


class ParameterError(ValueError):
    """Raised when parameters cannot be diagnosed or integrated."""


@dataclass(frozen=True)
class Diagnosis:
    xss: float
    yss: float
    axx: float
    axy: float
    ayx: float
    ayy: float
    trace: float
    determinant: float
    temporal_instability: bool
    spatial_instability: bool
    critical_b_temporal: float | None
    critical_b_spatial: float | None
    critical_wavelength: float | None
    regime: str
    summary_lines: tuple[str, ...]


def require_positive(name: str, value: float) -> None:
    if value <= 0:
        raise ParameterError(f"{name} must be positive")


def steady_state(parameters: Parameters) -> tuple[float, float]:
    require_positive("A", parameters.A)
    require_positive("k1", parameters.k1)
    require_positive("k3", parameters.k3)
    require_positive("k4", parameters.k4)
    xss = parameters.k1 * parameters.A / parameters.k4
    yss = parameters.k2 * parameters.k4 * parameters.B / (
        parameters.k1 * parameters.k3 * parameters.A
    )
    return xss, yss


def jacobian(parameters: Parameters) -> tuple[float, float, float, float]:
    xss, _ = steady_state(parameters)
    axx = parameters.k2 * parameters.B - parameters.k4
    axy = parameters.k3 * xss * xss
    ayx = -parameters.k2 * parameters.B
    ayy = -parameters.k3 * xss * xss
    return axx, axy, ayx, ayy


def kinetics(parameters: Parameters, x: float, y: float) -> tuple[float, float]:
    dx = (
        parameters.k1 * parameters.A
        - parameters.k2 * parameters.B * x
        + parameters.k3 * x * x * y
        - parameters.k4 * x
    )
    dy = parameters.k2 * parameters.B * x - parameters.k3 * x * x * y
    return dx, dy


def critical_b_temporal(parameters: Parameters) -> float:
    require_positive("k2", parameters.k2)
    require_positive("k4", parameters.k4)
    return (parameters.k1 * parameters.k1 * parameters.k3 * parameters.A * parameters.A) / (
        parameters.k2 * parameters.k4 * parameters.k4
    ) + parameters.k4 / parameters.k2


def critical_b_spatial(parameters: Parameters) -> float:
    require_positive("Dx", parameters.Dx)
    require_positive("Dy", parameters.Dy)
    require_positive("k2", parameters.k2)
    require_positive("k4", parameters.k4)
    ratio = parameters.Dx / parameters.Dy
    return (
        (ratio * parameters.k3 * parameters.k1 * parameters.k1 * parameters.A * parameters.A)
        / (parameters.k2 * parameters.k4 * parameters.k4)
        + 2 * math.sqrt(ratio * parameters.k3 / parameters.k4) * parameters.k1 * parameters.A / parameters.k2
        + parameters.k4 / parameters.k2
    )


def diagnose(parameters: Parameters) -> Diagnosis:
    if not parameters.kinetics and not parameters.diffusion:
        raise ParameterError("Static state, nothing occurs")

    if not parameters.kinetics:
        regime = "No reaction occurring. Simple diffusion toward equilibrium."
        return Diagnosis(
            xss=0.0,
            yss=0.0,
            axx=0.0,
            axy=0.0,
            ayx=0.0,
            ayy=0.0,
            trace=0.0,
            determinant=0.0,
            temporal_instability=False,
            spatial_instability=False,
            critical_b_temporal=None,
            critical_b_spatial=None,
            critical_wavelength=None,
            regime=regime,
            summary_lines=(regime,),
        )

    xss, yss = steady_state(parameters)
    axx, axy, ayx, ayy = jacobian(parameters)
    trace = axx + ayy
    determinant = axx * ayy - axy * ayx
    temporal_instability = not (trace < 0 and determinant > 0)

    spatial_instability = False
    wavelength: float | None = None
    critical_spatial: float | None = None
    if parameters.diffusion and parameters.Dx > 0 and parameters.Dy > 0:
        critical_spatial = critical_b_spatial(parameters)
        products_1 = axx * parameters.Dy + ayy * parameters.Dx
        products_2 = 2 * math.sqrt(parameters.Dx * parameters.Dy) * math.sqrt(determinant)
        if products_1 > products_2:
            spatial_instability = True
            lambda2_min = products_1 / (2 * parameters.Dx * parameters.Dy)
            lambda2_crit = lambda2_min - math.sqrt(
                lambda2_min * lambda2_min - determinant / (parameters.Dx * parameters.Dy)
            )
            if lambda2_crit > 0:
                wavelength = 2 * math.pi / math.sqrt(lambda2_crit)

    if temporal_instability and spatial_instability:
        regime = "Temporal instability and spatial instability: dynamic patterns."
    elif temporal_instability:
        regime = "Temporal instability: global oscillation."
        if parameters.diffusion:
            regime = "Temporal instability: local oscillation."
    elif spatial_instability:
        regime = "Spatial instability: static patterns. Diffusive instability."
    else:
        regime = "Temporally and spatially stable: no oscillation, no patterns."

    if not parameters.diffusion:
        if temporal_instability:
            regime = "Temporal instability: global oscillation. No diffusion occurring."
        else:
            regime = "Temporal stability: no oscillation. No diffusion occurring."

    lines = [
        "Brusselator",
        f"A -> X  k1={parameters.k1:g}    A={parameters.A:g}",
        f"X+B -> Y+W  k2={parameters.k2:g}    B={parameters.B:g}",
        f"2X+Y -> 3X  k3={parameters.k3:g}    Dx={parameters.Dx:g}",
        f"X -> W  k4={parameters.k4:g}    Dy={parameters.Dy:g}",
        "dX/dt = k1*A - k2*B*X + k3*X^2*Y - k4*X",
        "dY/dt = k2*B*X - k3*X^2*Y",
        f"Steady state: Xss={xss:.6g}  Yss={yss:.6g}",
        f"Jacobian: axx={axx:.6g}  axy={axy:.6g}  ayx={ayx:.6g}  ayy={ayy:.6g}",
        f"Critical B temporal={critical_b_temporal(parameters):.6g}",
        regime,
    ]
    if critical_spatial is not None:
        lines.append(f"Critical B spatial={critical_spatial:.6g}")
    if wavelength is not None:
        lines.append(f"Critical wavelength={wavelength:.6g}")
    if (not temporal_instability) and spatial_instability:
        lines.append("Diffusive instability")

    return Diagnosis(
        xss=xss,
        yss=yss,
        axx=axx,
        axy=axy,
        ayx=ayx,
        ayy=ayy,
        trace=trace,
        determinant=determinant,
        temporal_instability=temporal_instability,
        spatial_instability=spatial_instability,
        critical_b_temporal=critical_b_temporal(parameters),
        critical_b_spatial=critical_spatial,
        critical_wavelength=wavelength,
        regime=regime,
        summary_lines=tuple(lines),
    )


def stability_map(
    parameters: Parameters,
    samples: int = 99,
    a_max: float | None = None,
    b_max: float | None = None,
) -> tuple[list[float], list[float], list[list[str]]]:
    """Classify an A-B grid. Colors match the original four regimes."""

    if a_max is None:
        a_max = 0.1 * int(10 * parameters.A) * 2 if parameters.A > 0 else 1.0
    if b_max is None:
        b_max = 0.1 * int(10 * parameters.B) * 2 if parameters.B > 0 else 1.0
    a_values = [a_max * (k + 0.5) / samples for k in range(samples)]
    b_values = [b_max * (ell + 0.5) / samples for ell in range(samples)]
    cells: list[list[str]] = []
    for b in b_values:
        row: list[str] = []
        for a in a_values:
            point = parameters.with_updates(A=a, B=b, kinetics=True)
            try:
                diagnosis = diagnose(point)
            except ParameterError:
                row.append("invalid")
                continue
            if diagnosis.temporal_instability and diagnosis.spatial_instability:
                row.append("temporal_spatial")
            elif diagnosis.temporal_instability:
                row.append("temporal")
            elif diagnosis.spatial_instability:
                row.append("spatial")
            else:
                row.append("stable")
        cells.append(row)
    return a_values, b_values, cells
