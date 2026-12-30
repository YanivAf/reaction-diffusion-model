import math

import pytest

from brusselator.model import (
    ParameterError,
    critical_b_spatial,
    critical_b_temporal,
    diagnose,
    jacobian,
    kinetics,
    stability_map,
    steady_state,
)
from brusselator.parameters import Parameters, apply_zero_source_rules


def test_default_steady_state_and_jacobian() -> None:
    parameters = Parameters()
    xss, yss = steady_state(parameters)
    assert xss == pytest.approx(1.5)
    assert yss == pytest.approx(4.1 / 1.5)
    axx, axy, ayx, ayy = jacobian(parameters)
    assert axx == pytest.approx(3.1)
    assert axy == pytest.approx(2.25)
    assert ayx == pytest.approx(-4.1)
    assert ayy == pytest.approx(-2.25)


def test_kinetics_vanish_at_steady_state() -> None:
    parameters = Parameters()
    xss, yss = steady_state(parameters)
    dx, dy = kinetics(parameters, xss, yss)
    assert dx == pytest.approx(0.0, abs=1e-12)
    assert dy == pytest.approx(0.0, abs=1e-12)


def test_default_parameters_are_temporally_and_spatially_unstable() -> None:
    diagnosis = diagnose(Parameters())
    assert diagnosis.temporal_instability is True
    assert diagnosis.spatial_instability is True
    assert "dynamic patterns" in diagnosis.regime.lower()
    assert diagnosis.critical_wavelength is not None
    assert diagnosis.critical_wavelength > 0


def test_b_below_temporal_threshold_is_stable() -> None:
    parameters = Parameters(B=2.0)
    diagnosis = diagnose(parameters)
    assert parameters.B < critical_b_temporal(parameters)
    assert diagnosis.temporal_instability is False


def test_spatial_critical_b_and_wavelength_match_basic_formulas() -> None:
    parameters = Parameters()
    diagnosis = diagnose(parameters)
    expected_b = critical_b_spatial(parameters)
    assert diagnosis.critical_b_spatial == pytest.approx(expected_b)

    axx, axy, ayx, ayy = jacobian(parameters)
    determinant = axx * ayy - axy * ayx
    products_1 = axx * parameters.Dy + ayy * parameters.Dx
    lambda2_min = products_1 / (2 * parameters.Dx * parameters.Dy)
    lambda2_crit = lambda2_min - math.sqrt(
        lambda2_min * lambda2_min - determinant / (parameters.Dx * parameters.Dy)
    )
    expected_wavelength = 2 * math.pi / math.sqrt(lambda2_crit)
    assert diagnosis.critical_wavelength == pytest.approx(expected_wavelength)


def test_zero_source_switches_to_diffusion_only() -> None:
    switched = apply_zero_source_rules(Parameters(A=0))
    assert switched.kinetics is False
    assert switched.k1 == 0
    diagnosis = diagnose(switched)
    assert "diffusion" in diagnosis.regime.lower()


def test_static_state_is_rejected() -> None:
    with pytest.raises(ParameterError, match="Static state"):
        diagnose(Parameters(kinetics=False, diffusion=False, Dx=0, Dy=0))


def test_stability_map_marks_default_point_unstable() -> None:
    parameters = Parameters()
    a_values, b_values, cells = stability_map(parameters, samples=20)
    assert len(a_values) == 20
    assert len(b_values) == 20
    assert len(cells) == 20
    assert any(kind != "stable" for row in cells for kind in row)


def test_stability_map_covers_the_requested_window() -> None:
    parameters = Parameters()
    a_values, b_values, cells = stability_map(
        parameters, samples=20, a_max=4.0, b_max=10.0
    )
    assert a_values[0] == pytest.approx(0.1)
    assert a_values[-1] == pytest.approx(3.9)
    assert b_values[0] == pytest.approx(0.25)
    assert b_values[-1] == pytest.approx(9.75)
    assert len(cells) == 20
