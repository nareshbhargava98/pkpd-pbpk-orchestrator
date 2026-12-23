"""Tests for the Monte-Carlo population layer and local sensitivity analysis."""

from __future__ import annotations

import numpy as np
import pytest

from conftest import one_compartment_spec
from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.population import (
    CovariateDistribution,
    PopulationSpec,
    simulate_population,
)
from pbpk_orchestrator.sensitivity import exposure_metric, local_sensitivity


def small_spec(**kwargs: object) -> PopulationSpec:
    defaults: dict[str, object] = {
        "n_subjects": 24,
        "seed": 7,
        "percentiles": (5.0, 50.0, 95.0),
        "variability": {"systemic_clearance": 0.25, "central_volume": 0.15},
    }
    defaults.update(kwargs)
    return PopulationSpec(**defaults)  # type: ignore[arg-type]


def test_population_simulation_is_reproducible(one_compartment: PBPKModel) -> None:
    regimen = DosingRegimen.iv_bolus(100.0)
    first = simulate_population(
        one_compartment, regimen, 48.0, spec=small_spec(), n_points=241
    )
    second = simulate_population(
        one_compartment, regimen, 48.0, spec=small_spec(), n_points=241
    )
    assert np.allclose(first.individual_concentrations, second.individual_concentrations)

    different = simulate_population(
        one_compartment, regimen, 48.0, spec=small_spec(seed=8), n_points=241
    )
    assert not np.allclose(
        first.individual_concentrations, different.individual_concentrations
    )


def test_percentile_bands_are_ordered_and_bracket_the_individuals(
    one_compartment: PBPKModel,
) -> None:
    result = simulate_population(
        one_compartment,
        DosingRegimen.iv_bolus(100.0),
        48.0,
        spec=small_spec(n_subjects=40),
        n_points=241,
    )
    low, median, high = (result.band(p) for p in (5.0, 50.0, 95.0))
    assert np.all(low <= median + 1e-12)
    assert np.all(median <= high + 1e-12)
    assert np.all(result.individual_concentrations.min(axis=0) <= low + 1e-12)
    assert np.all(result.individual_concentrations.max(axis=0) >= high - 1e-12)
    assert result.individual_concentrations.shape == (40, result.time_h.size)
    assert len(result.nca) == 40


def test_log_normal_variability_is_centred_and_scaled(
    one_compartment: PBPKModel,
) -> None:
    # Without variability every subject with the same covariates is identical.
    fixed_covariates = CovariateDistribution(body_weight_cv=0.0, renal_function_cv=0.0)
    deterministic = simulate_population(
        one_compartment,
        DosingRegimen.iv_bolus(100.0),
        48.0,
        spec=small_spec(variability={}, covariates=fixed_covariates),
        n_points=241,
    )
    spread = np.ptp(np.array([n.clearance_l_per_h for n in deterministic.nca]))
    assert spread < 1e-9

    variable = simulate_population(
        one_compartment,
        DosingRegimen.iv_bolus(100.0),
        48.0,
        spec=small_spec(
            n_subjects=300,
            variability={"systemic_clearance": 0.3},
            covariates=fixed_covariates,
        ),
        n_points=121,
    )
    clearances = np.array([n.clearance_l_per_h for n in variable.nca])
    # P_i = P_pop * exp(eta_i): the geometric mean returns the typical value.
    assert float(np.exp(np.mean(np.log(clearances)))) == pytest.approx(2.0, rel=0.05)
    assert float(np.std(np.log(clearances))) == pytest.approx(0.3, rel=0.15)


def test_covariate_distribution_respects_its_bounds() -> None:
    covariates = CovariateDistribution(
        mean_body_weight_kg=70.0,
        body_weight_cv=0.6,
        min_body_weight_kg=50.0,
        max_body_weight_kg=90.0,
        renal_function_cv=0.6,
        min_renal_function=0.3,
        max_renal_function=1.2,
    )
    weights, renal = covariates.sample(np.random.default_rng(3), 500)
    assert weights.min() >= 50.0 and weights.max() <= 90.0
    assert renal.min() >= 0.3 and renal.max() <= 1.2


def test_population_summary_exposes_parameter_percentiles(
    pbpk_model: PBPKModel,
) -> None:
    result = simulate_population(
        pbpk_model,
        DosingRegimen.iv_bolus(100.0),
        48.0,
        spec=PopulationSpec(n_subjects=16, seed=7, percentiles=(5.0, 50.0, 95.0)),
        n_points=241,
    )
    percentiles = result.parameter_percentiles("clearance_l_per_h")
    assert set(percentiles) == {5.0, 50.0, 95.0}
    assert percentiles[5.0] <= percentiles[50.0] <= percentiles[95.0]
    assert "clearance_l_per_h" in result.summary()


def test_invalid_population_specifications_are_rejected() -> None:
    with pytest.raises(ValueError):
        PopulationSpec(n_subjects=0)
    with pytest.raises(ValueError):
        PopulationSpec(variability={"systemic_clearance": -0.1})
    with pytest.raises(ValueError):
        PopulationSpec(percentiles=(5.0, 150.0))


def test_auc_sensitivity_to_clearance_is_minus_one_for_linear_kinetics(
    one_compartment: PBPKModel,
) -> None:
    # For a one-compartment model AUC = Dose / CL, so d(lnAUC)/d(lnCL) = -1
    # and AUC does not depend on the volume of distribution at all.
    report = local_sensitivity(
        one_compartment,
        DosingRegimen.iv_bolus(100.0),
        duration_h=96.0,
        parameters=("systemic_clearance", "central_volume"),
        relative_step=0.01,
    )
    coefficients = {c.parameter: c.coefficient for c in report.coefficients}
    assert coefficients["systemic_clearance"] == pytest.approx(-1.0, abs=1e-3)
    assert coefficients["central_volume"] == pytest.approx(0.0, abs=1e-3)
    assert report.nominal_value == pytest.approx(50.0, rel=1e-3)


def test_sensitivity_ranking_and_interpretation(pbpk_model: PBPKModel) -> None:
    report = local_sensitivity(
        pbpk_model,
        DosingRegimen.iv_bolus(100.0),
        duration_h=48.0,
        parameters=(
            "fraction_unbound",
            "liver.intrinsic_clearance",
            "kidney.renal_clearance",
        ),
        relative_step=0.02,
    )
    ranked = report.ranked()
    magnitudes = [abs(c.coefficient) for c in ranked]
    assert magnitudes == sorted(magnitudes, reverse=True)
    assert all(c.coefficient < 0.0 for c in ranked)

    # Unbound fraction drives both eliminating organs, so its elasticity is
    # the sum of the two organ elasticities.
    by_name = {c.parameter: c.coefficient for c in report.coefficients}
    assert by_name["fraction_unbound"] == pytest.approx(
        by_name["liver.intrinsic_clearance"] + by_name["kidney.renal_clearance"],
        abs=0.02,
    )
    assert ranked[0].interpretation in {"strong", "moderate", "weak", "negligible"}
    assert "coefficients" in report.to_dict()


def test_oral_absorption_rate_does_not_change_total_exposure() -> None:
    model = PBPKModel.from_mapping(one_compartment_spec())
    report = local_sensitivity(
        model,
        DosingRegimen.oral(100.0),
        duration_h=120.0,
        parameters=("absorption_rate_constant", "fraction_unbound"),
        relative_step=0.05,
    )
    coefficients = {c.parameter: c.coefficient for c in report.coefficients}
    # With complete absorption and no first-pass loss, ka changes the shape of
    # the profile but not AUC.
    assert coefficients["absorption_rate_constant"] == pytest.approx(0.0, abs=1e-3)


def test_exposure_metric_supports_alternative_outputs(
    one_compartment: PBPKModel,
) -> None:
    regimen = DosingRegimen.iv_bolus(100.0)
    auc = exposure_metric(one_compartment, regimen, 96.0, metric="auc_inf_mg_h_per_l")
    cmax = exposure_metric(one_compartment, regimen, 96.0, metric="cmax_mg_per_l")
    assert auc == pytest.approx(50.0, rel=1e-3)
    assert cmax == pytest.approx(10.0, rel=1e-3)
    with pytest.raises(ValueError):
        exposure_metric(one_compartment, regimen, 96.0, metric="not_a_metric")
