"""Tests for the pharmacodynamic layer."""

from __future__ import annotations

import numpy as np
import pytest

from pbpk_orchestrator.model_spec import PDParameters
from pbpk_orchestrator.pd_models import (
    effect_compartment_concentration,
    emax,
    hysteresis_area,
    sigmoid_emax,
    simulate_effect,
    target_engagement,
)


def test_emax_is_half_maximal_at_the_ec50() -> None:
    assert float(emax(2.0, baseline=0.0, maximum=100.0, ec50=2.0)) == pytest.approx(50.0)
    assert float(emax(0.0, baseline=5.0, maximum=100.0, ec50=2.0)) == pytest.approx(5.0)
    # Saturation: the response approaches baseline + Emax.
    assert float(emax(1e6, baseline=5.0, maximum=100.0, ec50=2.0)) == pytest.approx(
        105.0, rel=1e-5
    )


def test_hill_coefficient_controls_steepness_but_not_the_ec50() -> None:
    for hill in (0.5, 1.0, 3.0):
        at_ec50 = float(sigmoid_emax(2.0, 0.0, 100.0, 2.0, hill=hill))
        assert at_ec50 == pytest.approx(50.0)

    low = 1.0
    shallow = float(sigmoid_emax(low, 0.0, 100.0, 2.0, hill=0.5))
    steep = float(sigmoid_emax(low, 0.0, 100.0, 2.0, hill=4.0))
    assert steep < shallow  # below EC50 a steeper curve gives less effect


def test_sigmoid_emax_is_monotonic_and_validated() -> None:
    c = np.linspace(0.0, 20.0, 200)
    response = sigmoid_emax(c, 0.0, 100.0, 2.0, hill=2.0)
    assert np.all(np.diff(response) > 0.0)
    with pytest.raises(ValueError):
        sigmoid_emax(c, 0.0, 100.0, 0.0)
    with pytest.raises(ValueError):
        sigmoid_emax(c, 0.0, 100.0, 1.0, hill=0.0)


def test_effect_compartment_matches_the_constant_input_solution() -> None:
    ke0 = 0.8
    t = np.linspace(0.0, 12.0, 2401)
    cp = np.full_like(t, 4.0)
    ce = effect_compartment_concentration(t, cp, ke0)
    analytical = 4.0 * (1.0 - np.exp(-ke0 * t))
    assert np.max(np.abs(ce - analytical)) < 1e-10


def test_effect_compartment_matches_the_mono_exponential_solution() -> None:
    ke0, ke = 0.9, 0.25
    t = np.linspace(0.0, 48.0, 9601)
    cp = 10.0 * np.exp(-ke * t)
    ce = effect_compartment_concentration(t, cp, ke0)
    # Convolution of a mono-exponential input with a first-order link.
    analytical = 10.0 * ke0 / (ke0 - ke) * (np.exp(-ke * t) - np.exp(-ke0 * t))
    assert np.max(np.abs(ce - analytical)) < 1e-5


def test_fast_equilibration_collapses_onto_the_plasma_profile() -> None:
    t = np.linspace(0.0, 24.0, 2401)
    cp = 10.0 * (np.exp(-0.2 * t) - np.exp(-1.2 * t))
    slow = effect_compartment_concentration(t, cp, 0.05)
    fast = effect_compartment_concentration(t, cp, 500.0)
    assert np.max(np.abs(fast - cp)) < 0.03 * float(np.max(cp))
    assert np.max(np.abs(slow - cp)) > 1.0
    assert float(t[int(np.argmax(slow))]) > float(t[int(np.argmax(cp))])
    with pytest.raises(ValueError):
        effect_compartment_concentration(t, cp, 0.0)


def test_effect_profile_reports_a_non_negative_hysteresis_lag() -> None:
    t = np.linspace(0.0, 36.0, 3601)
    cp = 6.0 * (np.exp(-0.25 * t) - np.exp(-1.1 * t))
    parameters = PDParameters(
        ec50_mg_per_l=1.0,
        hill_coefficient=1.5,
        effect_compartment_ke0_per_h=0.3,
        maximum_effect=100.0,
    )
    profile = simulate_effect(t, cp, parameters)

    assert profile.effect_site_delay_h > 0.0
    assert profile.peak_direct_effect > profile.peak_effect_site_effect
    loop_direct = abs(hysteresis_area(cp, profile.direct_effect))
    loop_site = hysteresis_area(cp, profile.effect_site_effect)
    assert loop_site > 0.0
    # A direct-effect model traces a single-valued curve, so it encloses
    # essentially no area compared with the delayed response.
    assert loop_direct < 1e-3 * loop_site

    summary = profile.summary()
    assert summary["time_of_peak_effect_h"] == pytest.approx(
        profile.time_of_peak_effect_h
    )


def test_target_engagement_follows_the_law_of_mass_action() -> None:
    t = np.linspace(0.0, 24.0, 241)
    kd = 0.5
    cp = np.full_like(t, kd)
    engagement = target_engagement(t, cp, kd_mg_per_l=kd, threshold=0.5)
    assert engagement.peak_occupancy == pytest.approx(0.5)
    assert engagement.average_occupancy == pytest.approx(0.5)
    assert engagement.time_above_threshold_h == pytest.approx(24.0)

    below = target_engagement(t, np.full_like(t, kd / 9.0), kd_mg_per_l=kd)
    assert below.peak_occupancy == pytest.approx(0.1)
    assert below.time_above_threshold_h == pytest.approx(0.0)
    assert set(below.to_dict()) >= {"kd_mg_per_l", "peak_occupancy"}

    with pytest.raises(ValueError):
        target_engagement(t, cp, kd_mg_per_l=0.0)
    with pytest.raises(ValueError):
        target_engagement(t, cp, kd_mg_per_l=kd, threshold=2.0)
