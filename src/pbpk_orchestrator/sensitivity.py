"""One-at-a-time local sensitivity analysis.

For a scalar model output ``Y`` and a parameter ``P`` the normalised local
sensitivity coefficient is the elasticity

``S = (dY/dP) * (P/Y)``

estimated by a symmetric central difference with a small relative
perturbation. ``S = 1`` means a 1 % increase in the parameter produces a 1 %
increase in the output; ``S = -1`` means a proportional decrease. This is the
standard local sensitivity measure used for PBPK model interrogation
(Saltelli, Ratto, Andres et al., *Global Sensitivity Analysis: The Primer*,
2008, chapter on local methods).

Local coefficients describe behaviour in the immediate neighbourhood of the
nominal parameter set only; they do not capture interactions or behaviour far
from the nominal point.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.nca import non_compartmental_analysis
from pbpk_orchestrator.pbpk import simulate

__all__ = [
    "DEFAULT_SENSITIVITY_PARAMETERS",
    "SensitivityCoefficient",
    "SensitivityReport",
    "exposure_metric",
    "local_sensitivity",
]

#: Parameters interrogated by default, expressed as multiplier keys accepted
#: by :meth:`PBPKModel.with_parameter_multipliers`.
DEFAULT_SENSITIVITY_PARAMETERS: tuple[str, ...] = (
    "central_volume",
    "liver.intrinsic_clearance",
    "kidney.renal_clearance",
    "peripheral.volume",
    "peripheral.partition_coefficient",
    "absorption_rate_constant",
    "fraction_unbound",
)


@dataclass(frozen=True, slots=True)
class SensitivityCoefficient:
    """Normalised local sensitivity of one output to one parameter."""

    parameter: str
    metric: str
    nominal_value: float
    coefficient: float
    relative_step: float

    @property
    def interpretation(self) -> str:
        magnitude = abs(self.coefficient)
        if magnitude < 0.05:
            return "negligible"
        if magnitude < 0.25:
            return "weak"
        if magnitude < 0.75:
            return "moderate"
        return "strong"

    def to_dict(self) -> dict[str, object]:
        return {
            "parameter": self.parameter,
            "metric": self.metric,
            "nominal_value": self.nominal_value,
            "coefficient": self.coefficient,
            "relative_step": self.relative_step,
            "interpretation": self.interpretation,
        }


@dataclass(frozen=True, slots=True)
class SensitivityReport:
    """All coefficients for one metric, ordered by absolute magnitude."""

    metric: str
    nominal_value: float
    coefficients: tuple[SensitivityCoefficient, ...]

    def ranked(self) -> tuple[SensitivityCoefficient, ...]:
        return tuple(
            sorted(self.coefficients, key=lambda c: abs(c.coefficient), reverse=True)
        )

    def to_dict(self) -> dict[str, object]:
        return {
            "metric": self.metric,
            "nominal_value": self.nominal_value,
            "coefficients": [c.to_dict() for c in self.ranked()],
        }


def exposure_metric(
    model: PBPKModel,
    regimen: DosingRegimen,
    duration_h: float,
    metric: str = "auc_inf_mg_h_per_l",
    n_points: int = 1201,
) -> float:
    """Simulate once and return a named NCA metric."""
    result = simulate(model, regimen, duration_h, n_points=n_points)
    bioavailability = model.oral_bioavailability() if "oral" in regimen.routes else 1.0
    analysis = non_compartmental_analysis(
        result.time_h,
        result.plasma_concentration,
        dose_mg=regimen.doses[0].amount_mg,
        bioavailability=bioavailability,
        interval_h=regimen.interval_h,
        n_doses=regimen.n_doses,
    )
    if not hasattr(analysis, metric):
        raise ValueError(f"unknown NCA metric: {metric}")
    value = getattr(analysis, metric)
    if value is None:
        raise ValueError(f"metric {metric!r} is not available for this regimen")
    return float(value)


def local_sensitivity(
    model: PBPKModel,
    regimen: DosingRegimen,
    duration_h: float,
    metric: str = "auc_inf_mg_h_per_l",
    parameters: Sequence[str] = DEFAULT_SENSITIVITY_PARAMETERS,
    relative_step: float = 0.02,
    objective: Callable[[PBPKModel], float] | None = None,
) -> SensitivityReport:
    """Compute normalised one-at-a-time sensitivity coefficients.

    Parameters
    ----------
    relative_step:
        Fractional perturbation applied up and down for the central
        difference. Values between 0.01 and 0.05 are usually a good
        compromise between truncation and numerical noise.
    objective:
        Optional custom scalar objective. Defaults to the chosen NCA metric.
    """
    if not 0.0 < relative_step < 0.5:
        raise ValueError("relative_step must lie in (0, 0.5)")

    evaluate = objective or (
        lambda candidate: exposure_metric(candidate, regimen, duration_h, metric)
    )
    nominal = evaluate(model)
    if nominal == 0.0:
        raise ValueError("nominal metric value is zero; sensitivity is undefined")

    coefficients: list[SensitivityCoefficient] = []
    for parameter in parameters:
        try:
            up = evaluate(model.with_parameter_multipliers({parameter: 1.0 + relative_step}))
            down = evaluate(
                model.with_parameter_multipliers({parameter: 1.0 - relative_step})
            )
        except KeyError:
            # Parameter not present in this model definition; skip it.
            continue
        coefficient = (up - down) / (2.0 * relative_step * nominal)
        coefficients.append(
            SensitivityCoefficient(
                parameter=parameter,
                metric=metric,
                nominal_value=float(nominal),
                coefficient=float(coefficient),
                relative_step=float(relative_step),
            )
        )

    if not coefficients:
        raise ValueError("no requested parameter exists in this model")

    return SensitivityReport(
        metric=metric,
        nominal_value=float(nominal),
        coefficients=tuple(coefficients),
    )
