"""Tests for configuration loading, the orchestrator facade and the CLI."""

from __future__ import annotations

import json

import numpy as np
import pytest

from conftest import one_compartment_spec
from pbpk_orchestrator.cli import build_parser, build_regimens, main
from pbpk_orchestrator.config_io import load_config
from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel
from pbpk_orchestrator.orchestrator import PKPDOrchestrator
from pbpk_orchestrator.report import DISCLAIMER


def test_json_model_definitions_round_trip(tmp_path) -> None:
    path = tmp_path / "model.json"
    path.write_text(json.dumps(one_compartment_spec()), encoding="utf-8")
    model = PBPKModel.from_file(path)
    assert model.central_volume_l == pytest.approx(10.0)
    assert load_config(path)["central"]["volume_l"] == 10.0

    with pytest.raises(FileNotFoundError):
        load_config(tmp_path / "missing.json")


def test_bundled_model_definition_is_physiologically_consistent(
    pbpk_model: PBPKModel,
) -> None:
    assert pbpk_model.n_states == len(pbpk_model.state_names)
    assert "cumulative_eliminated" in pbpk_model.state_names
    assert 0.0 < pbpk_model.drug.fraction_unbound <= 1.0
    # Tributary flows must add up: the liver drains its own arterial supply
    # plus the portal inflow from the gut wall.
    assert pbpk_model.outflow_blood_flow("liver") == pytest.approx(
        pbpk_model.compartment("liver").blood_flow_l_per_h
        + pbpk_model.compartment("gut_wall").blood_flow_l_per_h
    )
    assert "synthetic" in pbpk_model.description.lower() or "generic" in pbpk_model.description.lower()


def test_orchestrator_runs_a_regimen_and_serialises_results(
    pbpk_model: PBPKModel,
) -> None:
    orchestrator = PKPDOrchestrator(model=pbpk_model, duration_h=48.0, n_points=721)
    result = orchestrator.run(DosingRegimen.oral(100.0), label="oral test")

    assert result.label == "oral test"
    assert result.bioavailability_assumed == pytest.approx(
        pbpk_model.oral_bioavailability()
    )
    assert result.nca.cmax_mg_per_l > 0.0
    assert 0.0 <= result.engagement.peak_occupancy <= 1.0

    payload = result.to_dict()
    assert json.loads(json.dumps(payload))["label"] == "oral test"

    exposure = orchestrator.tissue_exposure(result)
    assert set(exposure) >= {"liver", "kidney", "peripheral"}
    assert all(value > 0.0 for value in exposure.values())


def test_orchestrator_dose_proportionality_is_linear(pbpk_model: PBPKModel) -> None:
    orchestrator = PKPDOrchestrator(model=pbpk_model, duration_h=48.0, n_points=721)
    areas = orchestrator.dose_proportionality(
        DosingRegimen.iv_bolus(100.0), factors=(0.5, 1.0, 4.0)
    )
    assert areas[1.0] / areas[0.5] == pytest.approx(2.0, rel=1e-5)
    assert areas[4.0] / areas[1.0] == pytest.approx(4.0, rel=1e-5)


def test_cli_builds_the_requested_regimens() -> None:
    parser = build_parser()
    demo = build_regimens(parser.parse_args([]))
    assert len(demo) == 4
    assert {label for label, _ in demo} == {
        "IV bolus 100 mg",
        "IV infusion 100 mg / 2 h",
        "Oral 100 mg single",
        "Oral 100 mg q12h x 10",
    }

    args = parser.parse_args(
        ["--regimen", "oral", "--dose", "25", "--n-doses", "3", "--interval", "8"]
    )
    (_, regimen), = build_regimens(args)
    assert regimen.total_dose_mg == pytest.approx(75.0)
    assert regimen.interval_h == pytest.approx(8.0)
    assert regimen.routes == {"oral"}


def test_cli_text_report_contains_the_disclaimer(tmp_path, capsys) -> None:
    out = tmp_path / "report.txt"
    exit_code = main(
        [
            "--regimen",
            "iv_bolus",
            "--dose",
            "50",
            "--duration",
            "48",
            "--subjects",
            "0",
            "--no-sensitivity",
            "--out",
            str(out),
        ]
    )
    assert exit_code == 0
    text = out.read_text(encoding="utf-8")
    assert DISCLAIMER in text
    assert "terminal half-life" in text
    assert "hypothetical" in text.lower()


def test_cli_json_report_is_machine_readable(tmp_path) -> None:
    out = tmp_path / "report.json"
    exit_code = main(
        [
            "--regimen",
            "oral",
            "--dose",
            "100",
            "--duration",
            "48",
            "--subjects",
            "8",
            "--out",
            str(out),
            "--format",
            "json",
        ]
    )
    assert exit_code == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["disclaimer"] == DISCLAIMER
    assert payload["analyses"][0]["nca"]["cmax_mg_per_l"] > 0.0
    assert len(payload["population"]["percentiles"]) >= 2
    assert payload["sensitivity"]["coefficients"]


def test_cli_rejects_an_unusable_model_file(tmp_path) -> None:
    broken = tmp_path / "broken.json"
    broken.write_text(json.dumps({"central": {"volume_l": -1.0}}), encoding="utf-8")
    with pytest.raises(ValueError):
        main(["--model", str(broken), "--subjects", "0", "--no-sensitivity"])


def test_simulation_grid_covers_the_requested_horizon(pbpk_model: PBPKModel) -> None:
    orchestrator = PKPDOrchestrator(model=pbpk_model, duration_h=36.0, n_points=361)
    result = orchestrator.run(DosingRegimen.iv_infusion(100.0, 1.5))
    time_h = result.simulation.time_h
    assert time_h[0] == pytest.approx(0.0)
    assert time_h[-1] == pytest.approx(36.0)
    assert np.all(np.diff(time_h) >= 0.0)
