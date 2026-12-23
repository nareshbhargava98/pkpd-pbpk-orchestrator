"""Shared fixtures and the ``src`` layout import hook."""

from __future__ import annotations

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pytest  # noqa: E402

from pbpk_orchestrator.model_spec import PBPKModel  # noqa: E402

ONE_COMPARTMENT_VOLUME_L = 10.0
ONE_COMPARTMENT_CLEARANCE_L_PER_H = 2.0


def one_compartment_spec(
    volume_l: float = ONE_COMPARTMENT_VOLUME_L,
    clearance_l_per_h: float = ONE_COMPARTMENT_CLEARANCE_L_PER_H,
    ka_per_h: float = 1.0,
    fraction_absorbed: float = 1.0,
) -> dict:
    """A minimal one-compartment model with a closed-form solution."""
    return {
        "name": "one-compartment reference",
        "central": {
            "name": "plasma",
            "volume_l": volume_l,
            "systemic_clearance_l_per_h": clearance_l_per_h,
        },
        "drug": {
            "fraction_unbound": 1.0,
            "absorption_rate_constant_per_h": ka_per_h,
            "fraction_absorbed": fraction_absorbed,
        },
        "compartments": [],
        "pd": {"ec50_mg_per_l": 1.0, "hill_coefficient": 1.0},
    }


@pytest.fixture(scope="session")
def one_compartment() -> PBPKModel:
    """One-compartment model: V = 10 L, CL = 2 L/h, ke = 0.2 1/h."""
    return PBPKModel.from_mapping(one_compartment_spec())


@pytest.fixture(scope="session")
def pbpk_model() -> PBPKModel:
    """The bundled six-state physiological model."""
    return PBPKModel.from_file()
