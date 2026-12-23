"""Population (Monte-Carlo) simulation with covariate effects.

Between-subject variability is applied as log-normal random effects on
selected structural parameters, the conventional parameterisation in
population PK:

``P_i = P_pop * exp(eta_i)``,  ``eta_i ~ N(0, omega^2)``

so that ``P_i`` is strictly positive and ``omega`` is approximately the
coefficient of variation for small values (Sheiner and Beal, 1980,
*J. Pharmacokinet. Biopharm.* 8, 553-571).

Covariates
----------
body weight
    Volumes scale with ``(WT/70)^1`` and flows/clearances with ``(WT/70)^0.75``
    (standard allometric scaling).
renal function
    A multiplicative factor on renal clearance, representing relative
    glomerular filtration capacity.

Both covariates are sampled per subject, so the reported percentile bands
include structural covariate spread as well as unexplained variability.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping, Sequence

import numpy as np

from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.nca import NCAResult, non_compartmental_analysis
from pbpk_orchestrator.pbpk import simulate

__all__ = [
    "DEFAULT_VARIABILITY",
    "CovariateDistribution",
    "PopulationResult",
    "PopulationSpec",
    "simulate_population",
]

#: Default log-normal standard deviations (omega) for structural parameters.
DEFAULT_VARIABILITY: dict[str, float] = {
    "liver.intrinsic_clearance": 0.30,
    "kidney.renal_clearance": 0.25,
    "peripheral.volume": 0.20,
    "central_volume": 0.15,
    "absorption_rate_constant": 0.35,
}


@dataclass(frozen=True, slots=True)
class CovariateDistribution:
    """Distribution of subject covariates in the virtual population."""

    mean_body_weight_kg: float = 70.0
    body_weight_cv: float = 0.18
    min_body_weight_kg: float = 40.0
    max_body_weight_kg: float = 140.0
    mean_renal_function: float = 1.0
    renal_function_cv: float = 0.22
    min_renal_function: float = 0.15
    max_renal_function: float = 1.6

    def sample(self, rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray]:
        """Draw ``n`` subject covariate pairs ``(weight, renal function)``."""
        weight = self.mean_body_weight_kg * np.exp(
            rng.normal(0.0, self.body_weight_cv, n)
        )
        renal = self.mean_renal_function * np.exp(
            rng.normal(0.0, self.renal_function_cv, n)
        )
        return (
            np.clip(weight, self.min_body_weight_kg, self.max_body_weight_kg),
            np.clip(renal, self.min_renal_function, self.max_renal_function),
        )


@dataclass(frozen=True, slots=True)
class PopulationSpec:
    """Configuration of a population simulation."""

    n_subjects: int = 200
    seed: int = 20260101
    variability: Mapping[str, float] = field(
        default_factory=lambda: dict(DEFAULT_VARIABILITY)
    )
    covariates: CovariateDistribution = field(default_factory=CovariateDistribution)
    percentiles: tuple[float, ...] = (5.0, 50.0, 95.0)

    def __post_init__(self) -> None:
        if self.n_subjects < 2:
            raise ValueError("n_subjects must be at least 2")
        for name, omega in self.variability.items():
            if omega < 0.0:
                raise ValueError(f"omega for {name!r} must be non-negative")
        if not all(0.0 <= p <= 100.0 for p in self.percentiles):
            raise ValueError("percentiles must lie in [0, 100]")


@dataclass(frozen=True, slots=True)
class PopulationResult:
    """Concentration bands and per-subject PK summaries."""

    time_h: np.ndarray
    percentiles: tuple[float, ...]
    concentration_bands: np.ndarray
    individual_concentrations: np.ndarray
    body_weights_kg: np.ndarray
    renal_functions: np.ndarray
    nca: tuple[NCAResult, ...]
    spec: PopulationSpec

    def band(self, percentile: float) -> np.ndarray:
        """Return the concentration-time band for one percentile."""
        return self.concentration_bands[self.percentiles.index(percentile)]

    def parameter_percentiles(self, attribute: str) -> dict[float, float]:
        """Percentiles of a derived NCA parameter across subjects."""
        values = np.array(
            [getattr(result, attribute) for result in self.nca], dtype=np.float64
        )
        return {
            float(p): float(np.percentile(values, p)) for p in self.spec.percentiles
        }

    def summary(self) -> dict[str, dict[float, float]]:
        """Percentile summary of the main exposure metrics."""
        return {
            attribute: self.parameter_percentiles(attribute)
            for attribute in (
                "cmax_mg_per_l",
                "auc_inf_mg_h_per_l",
                "half_life_h",
                "clearance_l_per_h",
            )
        }


def simulate_population(
    model: PBPKModel,
    regimen: DosingRegimen,
    duration_h: float,
    spec: PopulationSpec | None = None,
    n_points: int = 601,
) -> PopulationResult:
    """Run a seeded Monte-Carlo population simulation.

    Each virtual subject receives sampled covariates and sampled log-normal
    random effects; the resulting individual profiles are interpolated onto a
    common grid and summarised as percentile bands.
    """
    population = spec or PopulationSpec()
    rng = np.random.default_rng(population.seed)

    weights, renal = population.covariates.sample(rng, population.n_subjects)
    parameter_names: Sequence[str] = tuple(population.variability)
    omegas = np.array(
        [population.variability[name] for name in parameter_names], dtype=np.float64
    )
    etas = rng.normal(0.0, 1.0, size=(population.n_subjects, omegas.size)) * omegas

    grid = np.linspace(0.0, float(duration_h), n_points)
    profiles = np.empty((population.n_subjects, grid.size), dtype=np.float64)
    nca_results: list[NCAResult] = []

    bioavailability = (
        model.oral_bioavailability() if "oral" in regimen.routes else 1.0
    )

    for subject in range(population.n_subjects):
        multipliers = {
            name: float(np.exp(etas[subject, j]))
            for j, name in enumerate(parameter_names)
        }
        individual = model.with_covariates(
            body_weight_kg=float(weights[subject]),
            renal_function=float(renal[subject]),
        ).with_parameter_multipliers(multipliers)

        result = simulate(individual, regimen, duration_h, n_points=n_points)
        concentration = np.interp(grid, result.time_h, result.plasma_concentration)
        profiles[subject] = concentration
        nca_results.append(
            non_compartmental_analysis(
                result.time_h,
                result.plasma_concentration,
                dose_mg=regimen.doses[0].amount_mg,
                bioavailability=bioavailability,
                interval_h=regimen.interval_h,
                n_doses=regimen.n_doses,
            )
        )

    bands = np.percentile(profiles, population.percentiles, axis=0)
    return PopulationResult(
        time_h=grid,
        percentiles=tuple(float(p) for p in population.percentiles),
        concentration_bands=np.atleast_2d(bands),
        individual_concentrations=profiles,
        body_weights_kg=weights,
        renal_functions=renal,
        nca=tuple(nca_results),
        spec=population,
    )
