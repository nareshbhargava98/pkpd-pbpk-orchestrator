"""High-level orchestration of a complete PK/PD analysis.

:class:`PKPDOrchestrator` ties the pieces together: load a model definition,
simulate a regimen, run NCA, attach the PD layer, run a population simulation
and compute local sensitivity coefficients.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.nca import NCAResult, non_compartmental_analysis
from pbpk_orchestrator.pbpk import SimulationResult, simulate
from pbpk_orchestrator.pd_models import (
    EffectProfile,
    TargetEngagement,
    simulate_effect,
    target_engagement,
)
from pbpk_orchestrator.population import PopulationResult, PopulationSpec, simulate_population
from pbpk_orchestrator.sensitivity import (
    DEFAULT_SENSITIVITY_PARAMETERS,
    SensitivityReport,
    local_sensitivity,
)

__all__ = ["AnalysisResult", "PKPDOrchestrator"]


@dataclass(frozen=True, slots=True)
class AnalysisResult:
    """Everything produced for a single regimen."""

    label: str
    regimen: DosingRegimen
    simulation: SimulationResult
    nca: NCAResult
    effect: EffectProfile
    engagement: TargetEngagement
    bioavailability_assumed: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "regimen": self.regimen.label,
            "n_doses": self.regimen.n_doses,
            "interval_h": self.regimen.interval_h,
            "total_dose_mg": self.regimen.total_dose_mg,
            "bioavailability_assumed": self.bioavailability_assumed,
            "nca": self.nca.to_dict(),
            "pd": self.effect.summary(),
            "target_engagement": self.engagement.to_dict(),
            "mass_balance_error_mg": self.simulation.mass_balance_error(),
        }


@dataclass
class PKPDOrchestrator:
    """Facade over the simulation, analysis, population and sensitivity layers."""

    model: PBPKModel
    duration_h: float = 72.0
    n_points: int = 1441

    @classmethod
    def from_file(cls, path: str | Path | None = None, **kwargs: Any) -> "PKPDOrchestrator":
        """Build an orchestrator from a model definition file."""
        return cls(model=PBPKModel.from_file(path), **kwargs)

    # ------------------------------------------------------------- single run

    def run(
        self,
        regimen: DosingRegimen,
        label: str | None = None,
        duration_h: float | None = None,
    ) -> AnalysisResult:
        """Simulate one regimen and derive PK, PD and target-engagement output."""
        horizon = float(duration_h if duration_h is not None else self.duration_h)
        simulation = simulate(self.model, regimen, horizon, n_points=self.n_points)
        concentration = simulation.plasma_concentration

        bioavailability = (
            self.model.oral_bioavailability() if "oral" in regimen.routes else 1.0
        )
        analysis = non_compartmental_analysis(
            simulation.time_h,
            concentration,
            dose_mg=regimen.doses[0].amount_mg,
            bioavailability=bioavailability,
            interval_h=regimen.interval_h,
            n_doses=regimen.n_doses,
        )
        effect = simulate_effect(simulation.time_h, concentration, self.model.pd)
        engagement = target_engagement(
            simulation.time_h,
            concentration,
            kd_mg_per_l=self.model.pd.target_kd_mg_per_l,
            threshold=self.model.pd.engagement_threshold,
        )
        return AnalysisResult(
            label=label or regimen.label,
            regimen=regimen,
            simulation=simulation,
            nca=analysis,
            effect=effect,
            engagement=engagement,
            bioavailability_assumed=bioavailability,
        )

    # ------------------------------------------------------------- comparisons

    def compare(
        self, regimens: Sequence[tuple[str, DosingRegimen]]
    ) -> list[AnalysisResult]:
        """Run several labelled regimens through the same model."""
        return [self.run(regimen, label=label) for label, regimen in regimens]

    def dose_proportionality(
        self, regimen: DosingRegimen, factors: Sequence[float] = (0.5, 1.0, 2.0)
    ) -> dict[float, float]:
        """Return ``{factor: AUC_inf}`` to probe linearity of the kinetics."""
        return {
            float(factor): self.run(regimen.scaled(factor)).nca.auc_inf_mg_h_per_l
            for factor in factors
        }

    # ------------------------------------------------------------- population

    def population(
        self,
        regimen: DosingRegimen,
        spec: PopulationSpec | None = None,
        duration_h: float | None = None,
    ) -> PopulationResult:
        """Run a Monte-Carlo population simulation for a regimen."""
        horizon = float(duration_h if duration_h is not None else self.duration_h)
        return simulate_population(self.model, regimen, horizon, spec=spec)

    # ------------------------------------------------------------ sensitivity

    def sensitivity(
        self,
        regimen: DosingRegimen,
        metric: str = "auc_inf_mg_h_per_l",
        parameters: Sequence[str] = DEFAULT_SENSITIVITY_PARAMETERS,
        duration_h: float | None = None,
        relative_step: float = 0.02,
    ) -> SensitivityReport:
        """Compute normalised local sensitivity coefficients for a metric."""
        horizon = float(duration_h if duration_h is not None else self.duration_h)
        return local_sensitivity(
            self.model,
            regimen,
            horizon,
            metric=metric,
            parameters=parameters,
            relative_step=relative_step,
        )

    # ------------------------------------------------------------- diagnostics

    def tissue_exposure(self, result: AnalysisResult) -> dict[str, float]:
        """Area under the concentration-time curve in every tissue."""
        exposures: dict[str, float] = {}
        for name in (self.model.central_name, *[c.name for c in self.model.compartments]):
            exposures[name] = float(
                np.trapezoid(result.simulation.concentration(name), result.simulation.time_h)
            )
        return exposures
