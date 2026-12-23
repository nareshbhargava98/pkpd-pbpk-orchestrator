"""Tests for dosing regimens and non-compartmental analysis."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pbpk_orchestrator.dosing import DoseEvent, DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.nca import (
    accumulation_ratio_closed_form,
    auc_trapezoid,
    non_compartmental_analysis,
    terminal_slope,
)
from pbpk_orchestrator.pbpk import simulate

KE = 0.2


def test_regimen_constructors_schedule_the_expected_events() -> None:
    oral = DosingRegimen.oral(50.0, n_doses=4, interval_h=8.0)
    assert oral.n_doses == 4
    assert oral.total_dose_mg == pytest.approx(200.0)
    assert [d.time_h for d in oral.doses] == [0.0, 8.0, 16.0, 24.0]
    assert oral.routes == {"oral"}
    assert oral.is_multiple_dose

    infusion = DosingRegimen.iv_infusion(120.0, 4.0)
    assert infusion.doses[0].rate_mg_per_h == pytest.approx(30.0)
    assert infusion.infusion_rate(2.0) == pytest.approx(30.0)
    assert infusion.infusion_rate(4.5) == pytest.approx(0.0)


def test_breakpoints_include_every_discontinuity() -> None:
    regimen = DosingRegimen.iv_infusion(100.0, 2.0, n_doses=2, interval_h=12.0)
    breakpoints = regimen.breakpoints(30.0)
    for expected in (0.0, 2.0, 12.0, 14.0, 30.0):
        assert np.any(np.isclose(breakpoints, expected))
    assert np.all(np.diff(breakpoints) > 0.0)


def test_scaling_a_regimen_scales_every_dose() -> None:
    regimen = DosingRegimen.oral(100.0, n_doses=3, interval_h=6.0)
    scaled = regimen.scaled(2.5)
    assert scaled.total_dose_mg == pytest.approx(750.0)
    assert [d.time_h for d in scaled.doses] == [d.time_h for d in regimen.doses]


def test_invalid_dose_definitions_are_rejected() -> None:
    with pytest.raises(ValueError):
        DoseEvent(time_h=-1.0, amount_mg=10.0)
    with pytest.raises(ValueError):
        DoseEvent(time_h=0.0, amount_mg=-10.0)
    with pytest.raises(ValueError):
        DoseEvent(time_h=0.0, amount_mg=10.0, route="iv_infusion", duration_h=0.0)
    with pytest.raises(ValueError):
        DosingRegimen.oral(10.0, n_doses=3, interval_h=0.0)


def test_trapezoidal_auc_is_exact_for_a_straight_line() -> None:
    t = np.linspace(0.0, 10.0, 11)
    c = 2.0 + 3.0 * t
    assert auc_trapezoid(t, c) == pytest.approx(2.0 * 10.0 + 1.5 * 100.0)
    # Interpolated window endpoints: the integral from 2 to 5.
    assert auc_trapezoid(t, c, 2.0, 5.0) == pytest.approx(
        2.0 * 3.0 + 1.5 * (25.0 - 4.0)
    )


def test_trapezoidal_auc_converges_on_the_exponential_integral() -> None:
    exact = 10.0 / KE
    coarse = np.linspace(0.0, 400.0, 201)
    fine = np.linspace(0.0, 400.0, 20001)
    error_coarse = abs(auc_trapezoid(coarse, 10.0 * np.exp(-KE * coarse)) - exact)
    error_fine = abs(auc_trapezoid(fine, 10.0 * np.exp(-KE * fine)) - exact)
    assert error_fine < error_coarse / 100.0
    assert error_fine < 1e-3


def test_terminal_slope_recovers_a_known_rate_constant() -> None:
    t = np.linspace(0.0, 40.0, 401)
    c = 10.0 * np.exp(-KE * t)
    lambda_z, r_squared = terminal_slope(t, c)
    assert lambda_z == pytest.approx(KE, rel=1e-8)
    assert r_squared == pytest.approx(1.0, abs=1e-10)


def test_terminal_slope_ignores_the_absorption_phase() -> None:
    t = np.linspace(0.0, 48.0, 481)
    c = 10.0 * (np.exp(-KE * t) - np.exp(-1.5 * t))
    lambda_z, _ = terminal_slope(t, c)
    assert lambda_z == pytest.approx(KE, rel=1e-3)
    with pytest.raises(ValueError):
        terminal_slope(t, c, n_points=2)


def test_accumulation_ratio_closed_form_matches_the_superposition_series() -> None:
    lambda_z, tau = 0.2, 6.0
    series = sum(math.exp(-lambda_z * tau * n) for n in range(0, 4000))
    assert accumulation_ratio_closed_form(lambda_z, tau) == pytest.approx(series)
    with pytest.raises(ValueError):
        accumulation_ratio_closed_form(0.0, tau)


def test_nca_recovers_the_one_compartment_parameters(
    one_compartment: PBPKModel,
) -> None:
    result = simulate(one_compartment, DosingRegimen.iv_bolus(100.0), 60.0, n_points=1201)
    nca = non_compartmental_analysis(
        result.time_h, result.plasma_concentration, dose_mg=100.0
    )
    assert nca.cmax_mg_per_l == pytest.approx(10.0, rel=1e-6)
    assert nca.tmax_h == pytest.approx(0.0, abs=1e-9)
    assert nca.auc_inf_mg_h_per_l == pytest.approx(100.0 / 2.0, rel=1e-4)
    assert nca.half_life_h == pytest.approx(math.log(2.0) / KE, rel=1e-6)
    assert nca.clearance_l_per_h == pytest.approx(2.0, rel=1e-4)
    assert nca.volume_of_distribution_l == pytest.approx(10.0, rel=1e-4)


def test_steady_state_accumulation_matches_the_closed_form(
    one_compartment: PBPKModel,
) -> None:
    tau, n_doses = 6.0, 12
    regimen = DosingRegimen.iv_bolus(100.0, n_doses=n_doses, interval_h=tau)
    result = simulate(one_compartment, regimen, n_doses * tau, n_points=2401)
    nca = non_compartmental_analysis(
        result.time_h,
        result.plasma_concentration,
        dose_mg=100.0,
        interval_h=tau,
        n_doses=n_doses,
    )
    expected = accumulation_ratio_closed_form(KE, tau)
    assert nca.accumulation_ratio == pytest.approx(expected, rel=1e-3)
    assert nca.accumulation_ratio_closed_form == pytest.approx(expected, rel=1e-6)
    # At steady state Cavg = Dose / (CL * tau).
    assert nca.cavg_ss_mg_per_l == pytest.approx(100.0 / (2.0 * tau), rel=1e-3)
    assert nca.clearance_l_per_h == pytest.approx(2.0, rel=1e-3)
    assert nca.auc_tau_ss_mg_h_per_l == pytest.approx(100.0 / 2.0, rel=1e-3)
    assert nca.cmin_ss_mg_per_l < nca.cmax_mg_per_l


def test_nca_rejects_impossible_inputs() -> None:
    t = np.linspace(0.0, 10.0, 101)
    c = 5.0 * np.exp(-0.3 * t)
    with pytest.raises(ValueError):
        non_compartmental_analysis(t, c, dose_mg=0.0)
    with pytest.raises(ValueError):
        non_compartmental_analysis(t, c, dose_mg=10.0, bioavailability=1.5)
    with pytest.raises(ValueError):
        auc_trapezoid(t, c, 5.0, 1.0)


def test_bioavailability_enters_the_clearance_estimate() -> None:
    t = np.linspace(0.0, 60.0, 601)
    c = 10.0 * np.exp(-KE * t)
    full = non_compartmental_analysis(t, c, dose_mg=100.0, bioavailability=1.0)
    half = non_compartmental_analysis(t, c, dose_mg=100.0, bioavailability=0.5)
    assert half.clearance_l_per_h == pytest.approx(full.clearance_l_per_h / 2.0)
