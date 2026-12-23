"""Human-readable rendering of PK/PD analyses."""

from __future__ import annotations

import textwrap
from typing import Sequence

import numpy as np

from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.orchestrator import AnalysisResult
from pbpk_orchestrator.population import PopulationResult
from pbpk_orchestrator.sensitivity import SensitivityReport

__all__ = [
    "DISCLAIMER",
    "render_analysis",
    "render_model",
    "render_population",
    "render_report",
    "render_sensitivity",
]

_WIDTH = 78
DISCLAIMER = (
    "DISCLAIMER: research and educational use only. All parameters are generic "
    "simulated values; this software is not validated for clinical or "
    "regulatory use and must not be used to guide the treatment of any person."
)


def _rule(char: str = "-") -> str:
    return char * _WIDTH


def render_model(model: PBPKModel) -> str:
    """Render the structure and derived constants of the loaded model."""
    lines = [
        _rule("="),
        f"MODEL: {model.name}",
        _rule("="),
    ]
    if model.description:
        lines.extend(
            textwrap.wrap(
                model.description,
                width=_WIDTH,
                initial_indent="  ",
                subsequent_indent="  ",
            )
        )
        lines.append("")
    lines.extend([
        f"  compound            : {model.drug.name}",
        f"  body weight         : {model.physiology.body_weight_kg:.1f} kg",
        f"  renal function      : {model.physiology.renal_function:.2f} "
        "(relative to reference)",
        f"  fraction unbound    : {model.drug.fraction_unbound:.3f}",
        f"  ka / Fa             : {model.drug.absorption_rate_constant_per_h:.2f} 1/h"
        f" / {model.drug.fraction_absorbed:.2f}",
        "",
        f"  {'compartment':<14}{'V (L)':>9}{'Q (L/h)':>10}{'Kp':>7}"
        f"{'CLint (L/h)':>13}  drains to",
        _rule(),
        f"  {model.central_name:<14}{model.central_volume_l:>9.2f}"
        f"{'-':>10}{'-':>7}{model.systemic_clearance_l_per_h:>13.2f}  -",
    ])
    for compartment in model.compartments:
        clearance = (
            compartment.intrinsic_clearance_l_per_h
            + compartment.renal_clearance_l_per_h
        )
        lines.append(
            f"  {compartment.name:<14}{compartment.volume_l:>9.2f}"
            f"{compartment.blood_flow_l_per_h:>10.2f}"
            f"{compartment.partition_coefficient:>7.2f}{clearance:>13.2f}"
            f"  {compartment.outflow_to}"
        )

    try:
        extraction = model.hepatic_extraction_ratio()
        lines.extend(
            [
                "",
                f"  well-stirred hepatic extraction ratio : {extraction:.3f}",
                f"  predicted oral bioavailability F      : "
                f"{model.oral_bioavailability():.3f}",
            ]
        )
    except KeyError:
        pass
    return "\n".join(lines)


def render_analysis(result: AnalysisResult) -> str:
    """Render the PK, PD and target-engagement summary of one regimen."""
    nca = result.nca
    pd_summary = result.effect.summary()
    engagement = result.engagement

    lines = [
        _rule("="),
        f"REGIMEN: {result.label}",
        _rule("="),
        f"  total dose administered : {result.regimen.total_dose_mg:g} mg "
        f"({result.regimen.n_doses} dose(s))",
        f"  bioavailability assumed : {result.bioavailability_assumed:.3f}",
        f"  mass balance error      : {result.simulation.mass_balance_error():.2e} mg",
        "",
        "  Pharmacokinetics",
        _rule(),
        f"    Cmax                  {nca.cmax_mg_per_l:10.4f} mg/L",
        f"    Tmax                  {nca.tmax_h:10.3f} h",
        f"    AUC(0-t)              {nca.auc_last_mg_h_per_l:10.4f} mg*h/L",
        f"    AUC(0-inf)            {nca.auc_inf_mg_h_per_l:10.4f} mg*h/L",
        f"    terminal half-life    {nca.half_life_h:10.3f} h "
        f"(lambda_z r^2 = {nca.r_squared:.4f})",
        f"    clearance             {nca.clearance_l_per_h:10.3f} L/h",
        f"    volume of distribution{nca.volume_of_distribution_l:10.2f} L",
    ]
    if nca.accumulation_ratio is not None:
        lines.extend(
            [
                f"    AUC over tau at SS    {nca.auc_tau_ss_mg_h_per_l:10.4f} mg*h/L",
                f"    accumulation ratio    {nca.accumulation_ratio:10.3f} "
                f"(superposition closed form "
                f"{nca.accumulation_ratio_closed_form:.3f})",
                f"    Cavg at steady state  {nca.cavg_ss_mg_per_l:10.4f} mg/L",
                f"    Cmin at steady state  {nca.cmin_ss_mg_per_l:10.4f} mg/L",
            ]
        )

    lines.extend(
        [
            "",
            "  Pharmacodynamics (sigmoid Emax, effect compartment)",
            _rule(),
            f"    peak direct effect      {pd_summary['peak_direct_effect']:8.2f}",
            f"    peak effect-site effect {pd_summary['peak_effect_site_effect']:8.2f}",
            f"    time of peak effect     {pd_summary['time_of_peak_effect_h']:8.3f} h",
            f"    effect-site delay       {pd_summary['effect_site_delay_h']:8.3f} h",
            f"    hysteresis loop area    {pd_summary['hysteresis_area']:8.4f}",
            "",
            "  Target engagement",
            _rule(),
            f"    peak occupancy          {engagement.peak_occupancy:8.3f}",
            f"    average occupancy       {engagement.average_occupancy:8.3f}",
            f"    time above {engagement.threshold:.2f} occupancy "
            f"{engagement.time_above_threshold_h:8.3f} h",
        ]
    )
    return "\n".join(lines)


def render_population(result: PopulationResult) -> str:
    """Render population percentile bands for exposure metrics."""
    percentiles = result.spec.percentiles
    header = "".join(f"{f'P{p:g}':>12}" for p in percentiles)
    lines = [
        _rule("="),
        "POPULATION SIMULATION (Monte-Carlo, log-normal between-subject variability)",
        _rule("="),
        f"  subjects: {result.spec.n_subjects}   seed: {result.spec.seed}",
        f"  body weight  P50 = {np.percentile(result.body_weights_kg, 50):.1f} kg "
        f"(range {result.body_weights_kg.min():.1f}-{result.body_weights_kg.max():.1f})",
        f"  renal function P50 = {np.percentile(result.renal_functions, 50):.2f} "
        f"(range {result.renal_functions.min():.2f}-{result.renal_functions.max():.2f})",
        "",
        f"  {'metric':<26}{header}",
        _rule(),
    ]
    labels = {
        "cmax_mg_per_l": "Cmax (mg/L)",
        "auc_inf_mg_h_per_l": "AUC(0-inf) (mg*h/L)",
        "half_life_h": "half-life (h)",
        "clearance_l_per_h": "clearance (L/h)",
    }
    summary = result.summary()
    for attribute, label in labels.items():
        values = "".join(f"{summary[attribute][p]:>12.4f}" for p in percentiles)
        lines.append(f"  {label:<26}{values}")

    lines.extend(["", "  Plasma concentration bands (mg/L)", _rule()])
    lines.append(f"  {'time (h)':<12}" + "".join(f"{f'P{p:g}':>12}" for p in percentiles))
    sample_times = np.linspace(result.time_h[0], result.time_h[-1], 9)
    for t in sample_times:
        row = "".join(
            f"{float(np.interp(t, result.time_h, result.band(p))):>12.4f}"
            for p in percentiles
        )
        lines.append(f"  {t:<12.2f}{row}")
    return "\n".join(lines)


def render_sensitivity(report: SensitivityReport) -> str:
    """Render ranked one-at-a-time local sensitivity coefficients."""
    lines = [
        _rule("="),
        "LOCAL SENSITIVITY (one-at-a-time, normalised elasticities)",
        _rule("="),
        f"  metric: {report.metric}   nominal value: {report.nominal_value:.4f}",
        "",
        f"  {'parameter':<36}{'dY/Y per dP/P':>16}  interpretation",
        _rule(),
    ]
    for coefficient in report.ranked():
        lines.append(
            f"  {coefficient.parameter:<36}{coefficient.coefficient:>16.4f}"
            f"  {coefficient.interpretation}"
        )
    return "\n".join(lines)


def render_report(
    model: PBPKModel,
    analyses: Sequence[AnalysisResult],
    population: PopulationResult | None = None,
    sensitivity: SensitivityReport | None = None,
) -> str:
    """Assemble the full text report."""
    sections = [
        _rule("="),
        "PBPK / PK-PD SIMULATION REPORT",
        _rule("="),
        DISCLAIMER,
        "",
        render_model(model),
        "",
    ]
    sections.extend(render_analysis(analysis) + "\n" for analysis in analyses)

    if analyses:
        sections.extend(
            [
                _rule("="),
                "REGIMEN COMPARISON",
                _rule("="),
                f"{'regimen':<30}{'Cmax':>10}{'Tmax':>8}{'AUCinf':>12}"
                f"{'t1/2':>8}{'CL':>9}",
                _rule(),
            ]
        )
        for analysis in analyses:
            nca = analysis.nca
            sections.append(
                f"{analysis.label[:29]:<30}{nca.cmax_mg_per_l:>10.4f}"
                f"{nca.tmax_h:>8.2f}{nca.auc_inf_mg_h_per_l:>12.4f}"
                f"{nca.half_life_h:>8.2f}{nca.clearance_l_per_h:>9.2f}"
            )
        sections.append("")

    if population is not None:
        sections.extend([render_population(population), ""])
    if sensitivity is not None:
        sections.extend([render_sensitivity(sensitivity), ""])

    sections.append(DISCLAIMER)
    return "\n".join(sections)
