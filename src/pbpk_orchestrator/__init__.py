"""Configurable multi-compartment PBPK and PK/PD simulation.

Modules
-------
``model_spec``
    Declarative model definition loaded from JSON/YAML.
``dosing``
    IV bolus, IV infusion and oral single/multiple dosing regimens.
``pbpk``
    ODE assembly and integration with :func:`scipy.integrate.solve_ivp`.
``nca``
    Non-compartmental analysis: Cmax, Tmax, AUC, half-life, CL, Vz,
    accumulation ratio.
``pd_models``
    Emax / sigmoid-Emax, effect-compartment hysteresis and target engagement.
``population``
    Monte-Carlo between-subject variability with covariate effects.
``sensitivity``
    One-at-a-time normalised local sensitivity coefficients.
``orchestrator``
    High-level facade combining the above.

Research and educational use only; not validated for clinical or regulatory
use.
"""

from pbpk_orchestrator.dosing import DoseEvent, DosingRegimen
from pbpk_orchestrator.model_spec import (
    Compartment,
    DrugParameters,
    PBPKModel,
    PDParameters,
    Physiology,
)
from pbpk_orchestrator.nca import (
    NCAResult,
    accumulation_ratio_closed_form,
    auc_trapezoid,
    non_compartmental_analysis,
    terminal_slope,
)
from pbpk_orchestrator.orchestrator import AnalysisResult, PKPDOrchestrator
from pbpk_orchestrator.pbpk import SimulationResult, build_rhs, simulate
from pbpk_orchestrator.pd_models import (
    EffectProfile,
    TargetEngagement,
    effect_compartment_concentration,
    emax,
    sigmoid_emax,
    simulate_effect,
    target_engagement,
)
from pbpk_orchestrator.population import (
    CovariateDistribution,
    PopulationResult,
    PopulationSpec,
    simulate_population,
)
from pbpk_orchestrator.sensitivity import (
    SensitivityCoefficient,
    SensitivityReport,
    local_sensitivity,
)

__version__ = "0.1.0"

__all__ = [
    "AnalysisResult",
    "Compartment",
    "CovariateDistribution",
    "DoseEvent",
    "DosingRegimen",
    "DrugParameters",
    "EffectProfile",
    "NCAResult",
    "PBPKModel",
    "PDParameters",
    "PKPDOrchestrator",
    "Physiology",
    "PopulationResult",
    "PopulationSpec",
    "SensitivityCoefficient",
    "SensitivityReport",
    "SimulationResult",
    "TargetEngagement",
    "accumulation_ratio_closed_form",
    "auc_trapezoid",
    "build_rhs",
    "effect_compartment_concentration",
    "emax",
    "local_sensitivity",
    "non_compartmental_analysis",
    "sigmoid_emax",
    "simulate",
    "simulate_effect",
    "simulate_population",
    "target_engagement",
    "terminal_slope",
    "__version__",
]
