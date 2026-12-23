"""Numerical tests of the PBPK ODE engine against closed-form solutions."""

from __future__ import annotations

import numpy as np
import pytest

from conftest import one_compartment_spec
from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.nca import auc_trapezoid
from pbpk_orchestrator.pbpk import simulate

KE = 0.2  # CL / V = 2 / 10


def test_iv_bolus_matches_the_one_compartment_analytical_solution(
    one_compartment: PBPKModel,
) -> None:
    dose = 100.0
    result = simulate(one_compartment, DosingRegimen.iv_bolus(dose), 48.0, n_points=961)

    analytical = dose / 10.0 * np.exp(-KE * result.time_h)
    assert np.max(np.abs(result.plasma_concentration - analytical)) < 1e-7
    assert result.plasma_concentration[0] == pytest.approx(10.0, rel=1e-9)


def test_iv_infusion_matches_the_zero_order_analytical_solution(
    one_compartment: PBPKModel,
) -> None:
    rate, duration = 20.0, 6.0
    regimen = DosingRegimen.iv_infusion(rate * duration, duration)
    result = simulate(one_compartment, regimen, 48.0, n_points=961)

    t = result.time_h
    during = np.minimum(t, duration)
    analytical = rate / 2.0 * (1.0 - np.exp(-KE * during))
    after = t > duration
    analytical[after] *= np.exp(-KE * (t[after] - duration))

    assert np.max(np.abs(result.plasma_concentration - analytical)) < 1e-7
    # Plateau would be R/CL = 20/2 = 10 mg/L if the infusion ran to steady state.
    assert np.max(result.plasma_concentration) < 10.0


def test_long_infusion_reaches_the_steady_state_concentration(
    one_compartment: PBPKModel,
) -> None:
    rate, duration = 5.0, 120.0
    result = simulate(
        one_compartment,
        DosingRegimen.iv_infusion(rate * duration, duration),
        duration,
        n_points=1201,
    )
    assert result.plasma_concentration[-1] == pytest.approx(rate / 2.0, rel=1e-6)


def test_oral_dose_matches_the_bateman_function(one_compartment: PBPKModel) -> None:
    dose, ka, volume = 100.0, 1.0, 10.0
    result = simulate(one_compartment, DosingRegimen.oral(dose), 48.0, n_points=961)

    t = result.time_h
    analytical = (
        dose * ka / (volume * (ka - KE)) * (np.exp(-KE * t) - np.exp(-ka * t))
    )
    assert np.max(np.abs(result.plasma_concentration - analytical)) < 1e-7

    # Analytical Tmax = ln(ka/ke) / (ka - ke).
    expected_tmax = np.log(ka / KE) / (ka - KE)
    observed_tmax = float(t[int(np.argmax(result.plasma_concentration))])
    assert observed_tmax == pytest.approx(expected_tmax, abs=0.05)


def test_incomplete_absorption_scales_exposure_exactly(
    one_compartment: PBPKModel,
) -> None:
    partial = PBPKModel.from_mapping(one_compartment_spec(fraction_absorbed=0.6))
    full = simulate(one_compartment, DosingRegimen.oral(100.0), 72.0, n_points=961)
    reduced = simulate(partial, DosingRegimen.oral(100.0), 72.0, n_points=961)

    ratio = auc_trapezoid(
        reduced.time_h, reduced.plasma_concentration
    ) / auc_trapezoid(full.time_h, full.plasma_concentration)
    assert ratio == pytest.approx(0.6, rel=1e-6)


def test_dose_proportionality_holds_for_linear_kinetics(
    pbpk_model: PBPKModel,
) -> None:
    base = DosingRegimen.iv_bolus(50.0)
    areas = {}
    for factor in (1.0, 2.0, 10.0):
        result = simulate(pbpk_model, base.scaled(factor), 72.0, n_points=1441)
        areas[factor] = auc_trapezoid(result.time_h, result.plasma_concentration)

    assert areas[2.0] / areas[1.0] == pytest.approx(2.0, rel=1e-6)
    assert areas[10.0] / areas[1.0] == pytest.approx(10.0, rel=1e-6)


def test_superposition_holds_for_repeated_doses(one_compartment: PBPKModel) -> None:
    single = simulate(one_compartment, DosingRegimen.iv_bolus(100.0), 36.0, n_points=721)
    repeated = simulate(
        one_compartment,
        DosingRegimen.iv_bolus(100.0, n_doses=3, interval_h=6.0),
        36.0,
        n_points=721,
    )
    t = repeated.time_h
    # Dose times carry duplicated pre/post-dose samples; compare elsewhere.
    keep = ~np.isin(t, [0.0, 6.0, 12.0])
    t = t[keep]
    expected = np.zeros_like(t)
    for start in (0.0, 6.0, 12.0):
        mask = t >= start
        expected[mask] += np.interp(t[mask] - start, single.time_h, single.plasma_concentration)

    observed = repeated.plasma_concentration[keep]
    # Tolerance is dominated by interpolation of the single-dose profile.
    assert np.max(np.abs(observed - expected)) / np.max(observed) < 1e-4


def test_mass_is_conserved_for_every_route(pbpk_model: PBPKModel) -> None:
    regimens = (
        DosingRegimen.iv_bolus(100.0),
        DosingRegimen.iv_infusion(100.0, 3.0),
        DosingRegimen.oral(100.0, n_doses=4, interval_h=8.0),
    )
    for regimen in regimens:
        result = simulate(pbpk_model, regimen, 60.0, n_points=961)
        assert result.mass_balance_error() < 1e-6, regimen.label


def test_steady_state_clearance_equals_the_sum_of_organ_clearances(
    pbpk_model: PBPKModel,
) -> None:
    # Well-stirred organ clearance CL_i = Q_i * E_i, summed over eliminating organs.
    fu = pbpk_model.drug.fraction_unbound
    liver = pbpk_model.compartment("liver")
    kidney = pbpk_model.compartment("kidney")
    q_liver = pbpk_model.outflow_blood_flow("liver")
    q_kidney = pbpk_model.outflow_blood_flow("kidney")

    cl_hepatic = q_liver * (
        fu * liver.intrinsic_clearance_l_per_h
        / (q_liver + fu * liver.intrinsic_clearance_l_per_h)
    )
    cl_renal = q_kidney * (
        fu * kidney.renal_clearance_l_per_h
        / (q_kidney + fu * kidney.renal_clearance_l_per_h)
    )
    expected = cl_hepatic + cl_renal

    rate, duration = 10.0, 240.0
    result = simulate(
        pbpk_model,
        DosingRegimen.iv_infusion(rate * duration, duration),
        duration,
        n_points=2401,
    )
    observed = rate / float(result.plasma_concentration[-1])
    assert observed == pytest.approx(expected, rel=1e-4)


def test_first_pass_metabolism_reproduces_the_well_stirred_bioavailability(
    pbpk_model: PBPKModel,
) -> None:
    oral = simulate(pbpk_model, DosingRegimen.oral(100.0), 96.0, n_points=1921)
    intravenous = simulate(
        pbpk_model, DosingRegimen.iv_bolus(100.0), 96.0, n_points=1921
    )
    observed = auc_trapezoid(
        oral.time_h, oral.plasma_concentration
    ) / auc_trapezoid(intravenous.time_h, intravenous.plasma_concentration)

    assert observed == pytest.approx(pbpk_model.oral_bioavailability(), rel=0.01)
    assert 0.0 < pbpk_model.hepatic_extraction_ratio() < 1.0


def test_tissue_concentrations_respect_the_partition_coefficients(
    pbpk_model: PBPKModel,
) -> None:
    rate, duration = 10.0, 240.0
    result = simulate(
        pbpk_model,
        DosingRegimen.iv_infusion(rate * duration, duration),
        duration,
        n_points=2401,
    )
    plasma = float(result.plasma_concentration[-1])
    # A non-eliminating tissue equilibrates to Kp times the plasma concentration.
    peripheral = pbpk_model.compartment("peripheral")
    observed = float(result.concentration("peripheral")[-1]) / plasma
    assert observed == pytest.approx(peripheral.partition_coefficient, rel=1e-4)


def test_model_topology_is_data_driven() -> None:
    spec = one_compartment_spec()
    spec["compartments"] = [
        {
            "name": "muscle",
            "volume_l": 25.0,
            "blood_flow_l_per_h": 40.0,
            "partition_coefficient": 2.0,
        }
    ]
    model = PBPKModel.from_mapping(spec)
    assert model.state_names == (
        "gut_lumen",
        "plasma",
        "muscle",
        "cumulative_eliminated",
    )
    result = simulate(model, DosingRegimen.iv_bolus(100.0), 48.0, n_points=481)
    assert result.amounts_mg.shape[1] == 4
    assert np.all(result.concentration("muscle") >= 0.0)
    assert result.mass_balance_error() < 1e-6


def test_invalid_model_definitions_are_rejected() -> None:
    spec = one_compartment_spec()
    spec["compartments"] = [
        {"name": "ghost", "volume_l": 1.0, "outflow_to": "nowhere"}
    ]
    with pytest.raises(ValueError, match="unknown outflow_to"):
        PBPKModel.from_mapping(spec)

    duplicate = one_compartment_spec()
    duplicate["compartments"] = [
        {"name": "x", "volume_l": 1.0},
        {"name": "x", "volume_l": 2.0},
    ]
    with pytest.raises(ValueError, match="unique"):
        PBPKModel.from_mapping(duplicate)


def test_allometric_covariate_scaling_follows_the_stated_exponents(
    pbpk_model: PBPKModel,
) -> None:
    scaled = pbpk_model.with_covariates(body_weight_kg=140.0, renal_function=0.5)
    ratio = 2.0

    assert scaled.central_volume_l == pytest.approx(
        pbpk_model.central_volume_l * ratio
    )
    assert scaled.compartment("liver").blood_flow_l_per_h == pytest.approx(
        pbpk_model.compartment("liver").blood_flow_l_per_h * ratio**0.75
    )
    assert scaled.compartment("kidney").renal_clearance_l_per_h == pytest.approx(
        pbpk_model.compartment("kidney").renal_clearance_l_per_h * ratio**0.75 * 0.5
    )


def test_reduced_renal_function_increases_exposure(pbpk_model: PBPKModel) -> None:
    healthy = simulate(
        pbpk_model.with_covariates(renal_function=1.0),
        DosingRegimen.iv_bolus(100.0),
        72.0,
        n_points=1441,
    )
    impaired = simulate(
        pbpk_model.with_covariates(renal_function=0.2),
        DosingRegimen.iv_bolus(100.0),
        72.0,
        n_points=1441,
    )
    auc_healthy = auc_trapezoid(healthy.time_h, healthy.plasma_concentration)
    auc_impaired = auc_trapezoid(impaired.time_h, impaired.plasma_concentration)
    assert auc_impaired > auc_healthy * 1.05
