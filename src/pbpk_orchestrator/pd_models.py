"""Pharmacodynamic models.

Direct effect
    The Emax and sigmoid (Hill) Emax models,
    ``E = E0 + Emax * C^h / (EC50^h + C^h)`` (Hill, 1910, *J. Physiol.* 40,
    iv-vii; Holford and Sheiner, 1981, *Clin. Pharmacokinet.* 6, 429-453).

Effect compartment
    A hypothetical effect site linked to plasma by a first-order rate constant
    ``ke0``, ``dCe/dt = ke0 * (Cp - Ce)``, which reproduces counter-clockwise
    hysteresis between plasma concentration and effect (Sheiner, Stanski,
    Vozeh, Miller and Ham, 1979, *Clin. Pharmacol. Ther.* 25, 358-371).

Target engagement
    Equilibrium receptor occupancy ``C / (C + Kd)`` from the law of mass
    action, reported over time together with the time spent above a
    user-specified occupancy threshold.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from pbpk_orchestrator.model_spec import PDParameters

__all__ = [
    "EffectProfile",
    "TargetEngagement",
    "effect_compartment_concentration",
    "emax",
    "hysteresis_area",
    "sigmoid_emax",
    "simulate_effect",
    "target_engagement",
]


def emax(
    concentration: np.ndarray | float,
    baseline: float,
    maximum: float,
    ec50: float,
) -> np.ndarray:
    """Direct-effect Emax model (Hill coefficient fixed at 1)."""
    return sigmoid_emax(concentration, baseline, maximum, ec50, hill=1.0)


def sigmoid_emax(
    concentration: np.ndarray | float,
    baseline: float,
    maximum: float,
    ec50: float,
    hill: float = 1.0,
) -> np.ndarray:
    """Sigmoid (Hill) Emax model."""
    if ec50 <= 0.0:
        raise ValueError("ec50 must be positive")
    if hill <= 0.0:
        raise ValueError("hill must be positive")
    c = np.clip(np.asarray(concentration, dtype=np.float64), 0.0, None)
    numerator = c**hill
    return baseline + maximum * numerator / (ec50**hill + numerator)


def effect_compartment_concentration(
    time_h: np.ndarray, plasma_concentration: np.ndarray, ke0_per_h: float
) -> np.ndarray:
    """Solve ``dCe/dt = ke0 * (Cp - Ce)`` on the supplied grid.

    An exact piecewise-linear convolution is used: between two grid points the
    plasma concentration is treated as linear in time, which gives a closed
    form and avoids introducing a second numerical integrator.
    """
    if ke0_per_h <= 0.0:
        raise ValueError("ke0_per_h must be positive")
    t = np.asarray(time_h, dtype=np.float64)
    cp = np.asarray(plasma_concentration, dtype=np.float64)
    if t.shape != cp.shape:
        raise ValueError("time and concentration must have the same shape")

    ce = np.zeros_like(cp)
    for i in range(1, t.size):
        dt = t[i] - t[i - 1]
        if dt <= 0.0:
            ce[i] = ce[i - 1]
            continue
        slope = (cp[i] - cp[i - 1]) / dt
        decay = np.exp(-ke0_per_h * dt)
        # Exact solution of a linear ODE with a ramp forcing function.
        ce[i] = (
            ce[i - 1] * decay
            + cp[i - 1] * (1.0 - decay)
            + slope * (dt - (1.0 - decay) / ke0_per_h)
        )
    return ce


@dataclass(frozen=True, slots=True)
class EffectProfile:
    """Direct and effect-compartment responses over time."""

    time_h: np.ndarray
    plasma_concentration: np.ndarray
    effect_site_concentration: np.ndarray
    direct_effect: np.ndarray
    effect_site_effect: np.ndarray
    parameters: PDParameters

    @property
    def peak_direct_effect(self) -> float:
        return float(np.max(self.direct_effect))

    @property
    def peak_effect_site_effect(self) -> float:
        return float(np.max(self.effect_site_effect))

    @property
    def time_of_peak_effect_h(self) -> float:
        """Time of the effect-site maximum at or after the plasma maximum.

        Restricting the search to times at or after the plasma peak keeps the
        hysteresis lag well defined for multiple-dose profiles, where the
        global effect-site maximum can fall in an earlier dosing interval.
        """
        plasma_peak = int(np.argmax(self.plasma_concentration))
        offset = int(np.argmax(self.effect_site_effect[plasma_peak:]))
        return float(self.time_h[plasma_peak + offset])

    @property
    def effect_site_delay_h(self) -> float:
        """Lag between the plasma peak and the following effect-site peak."""
        plasma_peak = float(self.time_h[int(np.argmax(self.plasma_concentration))])
        return float(self.time_of_peak_effect_h - plasma_peak)

    def summary(self) -> dict[str, float]:
        return {
            "peak_direct_effect": self.peak_direct_effect,
            "peak_effect_site_effect": self.peak_effect_site_effect,
            "time_of_peak_effect_h": self.time_of_peak_effect_h,
            "effect_site_delay_h": self.effect_site_delay_h,
            "hysteresis_area": hysteresis_area(
                self.plasma_concentration, self.effect_site_effect
            ),
        }


def simulate_effect(
    time_h: np.ndarray,
    plasma_concentration: np.ndarray,
    parameters: PDParameters,
) -> EffectProfile:
    """Compute direct and effect-compartment responses for a PK profile."""
    ce = effect_compartment_concentration(
        time_h, plasma_concentration, parameters.effect_compartment_ke0_per_h
    )
    kwargs = {
        "baseline": parameters.baseline_effect,
        "maximum": parameters.maximum_effect,
        "ec50": parameters.ec50_mg_per_l,
        "hill": parameters.hill_coefficient,
    }
    return EffectProfile(
        time_h=np.asarray(time_h, dtype=np.float64),
        plasma_concentration=np.asarray(plasma_concentration, dtype=np.float64),
        effect_site_concentration=ce,
        direct_effect=sigmoid_emax(plasma_concentration, **kwargs),
        effect_site_effect=sigmoid_emax(ce, **kwargs),
        parameters=parameters,
    )


def hysteresis_area(
    concentration: np.ndarray, effect: np.ndarray
) -> float:
    """Signed area enclosed by the concentration-effect loop (shoelace formula).

    A non-zero value indicates hysteresis: effect is not a single-valued
    function of plasma concentration. With the shoelace orientation used here
    a positive value corresponds to the counter-clockwise loop produced by an
    effect-site delay, and a direct-effect model gives zero.
    """
    x = np.asarray(concentration, dtype=np.float64)
    y = np.asarray(effect, dtype=np.float64)
    if x.shape != y.shape:
        raise ValueError("concentration and effect must have the same shape")
    return float(0.5 * np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]))


@dataclass(frozen=True, slots=True)
class TargetEngagement:
    """Fractional receptor occupancy over time."""

    time_h: np.ndarray
    occupancy: np.ndarray
    kd_mg_per_l: float
    threshold: float

    @property
    def peak_occupancy(self) -> float:
        return float(np.max(self.occupancy))

    @property
    def average_occupancy(self) -> float:
        span = float(self.time_h[-1] - self.time_h[0])
        if span <= 0.0:
            return float(self.occupancy[0])
        return float(np.trapezoid(self.occupancy, self.time_h) / span)

    @property
    def time_above_threshold_h(self) -> float:
        """Duration for which occupancy exceeds the threshold."""
        above = (self.occupancy >= self.threshold).astype(np.float64)
        return float(np.trapezoid(above, self.time_h))

    def to_dict(self) -> dict[str, float]:
        payload = {
            "kd_mg_per_l": self.kd_mg_per_l,
            "threshold": self.threshold,
            "peak_occupancy": self.peak_occupancy,
            "average_occupancy": self.average_occupancy,
            "time_above_threshold_h": self.time_above_threshold_h,
        }
        return payload


def target_engagement(
    time_h: np.ndarray,
    concentration: np.ndarray,
    kd_mg_per_l: float,
    threshold: float = 0.5,
) -> TargetEngagement:
    """Equilibrium occupancy ``C / (C + Kd)`` over time."""
    if kd_mg_per_l <= 0.0:
        raise ValueError("kd_mg_per_l must be positive")
    if not 0.0 <= threshold <= 1.0:
        raise ValueError("threshold must lie in [0, 1]")
    c = np.clip(np.asarray(concentration, dtype=np.float64), 0.0, None)
    return TargetEngagement(
        time_h=np.asarray(time_h, dtype=np.float64),
        occupancy=c / (c + kd_mg_per_l),
        kd_mg_per_l=float(kd_mg_per_l),
        threshold=float(threshold),
    )
