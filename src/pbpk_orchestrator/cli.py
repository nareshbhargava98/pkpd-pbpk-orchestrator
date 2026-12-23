"""Command-line interface for the PBPK / PK-PD orchestrator.

Examples
--------
Run the default demonstration (IV bolus, IV infusion, oral single and oral
multiple dosing, plus population and sensitivity analysis)::

    pbpk-run

Single regimen with a custom model definition::

    pbpk-run --model my_model.json --regimen oral --dose 50 --n-doses 10 \
        --interval 8 --duration 120 --format json --out run.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.orchestrator import AnalysisResult, PKPDOrchestrator
from pbpk_orchestrator.population import PopulationSpec
from pbpk_orchestrator.report import DISCLAIMER, render_report
from pbpk_orchestrator.sensitivity import SensitivityReport

DEFAULT_SEED = 20260101

__all__ = ["build_parser", "build_regimens", "main"]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pbpk-run",
        description="Physiologically based PK/PD simulation. " + DISCLAIMER,
    )
    parser.add_argument("--model", default=None, help="Model definition (JSON/YAML).")
    parser.add_argument(
        "--regimen",
        choices=("demo", "iv_bolus", "iv_infusion", "oral"),
        default="demo",
        help="Regimen to simulate; 'demo' runs a four-regimen comparison.",
    )
    parser.add_argument("--dose", type=float, default=100.0, help="Dose in mg.")
    parser.add_argument("--n-doses", type=int, default=1, help="Number of doses.")
    parser.add_argument(
        "--interval", type=float, default=12.0, help="Dosing interval in hours."
    )
    parser.add_argument(
        "--infusion-duration",
        type=float,
        default=2.0,
        help="Infusion duration in hours (iv_infusion only).",
    )
    parser.add_argument(
        "--duration", type=float, default=None, help="Simulation horizon in hours."
    )
    parser.add_argument(
        "--subjects", type=int, default=200, help="Virtual subjects (0 disables)."
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Random seed.")
    parser.add_argument(
        "--no-sensitivity", action="store_true", help="Skip sensitivity analysis."
    )
    parser.add_argument("--format", choices=("text", "json"), default="text")
    parser.add_argument("--out", default=None, help="Write the report to this file.")
    return parser


def build_regimens(args: argparse.Namespace) -> list[tuple[str, DosingRegimen]]:
    """Translate CLI arguments into labelled regimens."""
    if args.regimen == "demo":
        return [
            ("IV bolus 100 mg", DosingRegimen.iv_bolus(100.0)),
            ("IV infusion 100 mg / 2 h", DosingRegimen.iv_infusion(100.0, 2.0)),
            ("Oral 100 mg single", DosingRegimen.oral(100.0)),
            (
                "Oral 100 mg q12h x 10",
                DosingRegimen.oral(100.0, n_doses=10, interval_h=12.0),
            ),
        ]
    if args.regimen == "iv_bolus":
        regimen = DosingRegimen.iv_bolus(
            args.dose, n_doses=args.n_doses, interval_h=args.interval
        )
    elif args.regimen == "iv_infusion":
        regimen = DosingRegimen.iv_infusion(
            args.dose,
            duration_h=args.infusion_duration,
            n_doses=args.n_doses,
            interval_h=args.interval,
        )
    else:
        regimen = DosingRegimen.oral(
            args.dose, n_doses=args.n_doses, interval_h=args.interval
        )
    return [(regimen.label, regimen)]


def _default_duration(regimens: list[tuple[str, DosingRegimen]]) -> float:
    """Simulate past the last dose so the terminal phase is observable."""
    last = max(
        regimen.doses[-1].time_h + (regimen.interval_h or 0.0)
        for _, regimen in regimens
    )
    return float(max(72.0, last + 48.0))


def _json_payload(
    orchestrator: PKPDOrchestrator,
    analyses: list[AnalysisResult],
    population: Any,
    sensitivity: SensitivityReport | None,
) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "disclaimer": DISCLAIMER,
        "model": {
            "name": orchestrator.model.name,
            "compound": orchestrator.model.drug.name,
            "compartments": [c.name for c in orchestrator.model.compartments],
            "central": orchestrator.model.central_name,
            "predicted_oral_bioavailability": orchestrator.model.oral_bioavailability(),
        },
        "analyses": [analysis.to_dict() for analysis in analyses],
    }
    if population is not None:
        payload["population"] = {
            "n_subjects": population.spec.n_subjects,
            "seed": population.spec.seed,
            "percentiles": list(population.spec.percentiles),
            "summary": {
                metric: {str(k): v for k, v in bands.items()}
                for metric, bands in population.summary().items()
            },
            "time_h": population.time_h.tolist(),
            "concentration_bands": np.asarray(
                population.concentration_bands
            ).tolist(),
        }
    if sensitivity is not None:
        payload["sensitivity"] = sensitivity.to_dict()
    return payload


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    orchestrator = PKPDOrchestrator.from_file(args.model)
    regimens = build_regimens(args)
    duration = float(args.duration) if args.duration else _default_duration(regimens)
    orchestrator.duration_h = duration

    analyses = orchestrator.compare(regimens)

    population = None
    if args.subjects > 0:
        population = orchestrator.population(
            regimens[-1][1],
            spec=PopulationSpec(n_subjects=args.subjects, seed=args.seed),
        )

    sensitivity = None
    if not args.no_sensitivity:
        sensitivity = orchestrator.sensitivity(regimens[0][1])

    if args.format == "json":
        output = json.dumps(
            _json_payload(orchestrator, analyses, population, sensitivity), indent=2
        )
    else:
        output = render_report(
            orchestrator.model, analyses, population=population, sensitivity=sensitivity
        )

    if args.out:
        target = Path(args.out)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(output + "\n", encoding="utf-8")
        print(f"report written to {target}")
    else:
        print(output)
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
