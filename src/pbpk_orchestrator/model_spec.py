"""Declarative description of a PBPK model.

The structure of the model - which compartments exist, how blood flows connect
them, where drug is absorbed and where it is eliminated - is **data**. It is
read from a JSON (or optionally YAML) document so that a new physiology or a
new drug does not require a code change.

Units
-----
volumes
    litres (L)
blood flows
    litres per hour (L/h)
clearances
    litres per hour (L/h), expressed as intrinsic clearances acting on the
    unbound concentration unless otherwise stated
rate constants
    per hour (1/h)
amounts
    milligrams (mg); concentrations are therefore mg/L

Model equations
---------------
Each non-central compartment is treated as a well-stirred, perfusion-limited
tissue (Rowland, Benet and Graham, 1973, *J. Pharmacokinet. Biopharm.* 1,
123-136; Wilkinson and Shand, 1975, *Clin. Pharmacol. Ther.* 18, 377-390):

``V_t dC_t/dt = Q_in * C_in - Q_out * (C_t / Kp_t) - CL_int * fu * (C_t / Kp_t)``

where ``C_t / Kp_t`` is the concentration of drug leaving the tissue in the
emergent blood. Gut wall drains into the liver rather than into the systemic
circulation, which reproduces hepatic first-pass extraction without any
special-case code.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Mapping

from pbpk_orchestrator.config_io import load_config

DEFAULT_MODEL_CONFIG = Path(__file__).parent / "config" / "default_model.json"

#: Allometric exponents (West, Brown and Enquist, 1997, Science 276, 122-126;
#: applied to pharmacokinetics as in standard population PK practice).
ALLOMETRIC_VOLUME_EXPONENT = 1.0
ALLOMETRIC_FLOW_EXPONENT = 0.75
REFERENCE_BODY_WEIGHT_KG = 70.0

__all__ = [
    "ALLOMETRIC_FLOW_EXPONENT",
    "ALLOMETRIC_VOLUME_EXPONENT",
    "Compartment",
    "DEFAULT_MODEL_CONFIG",
    "DrugParameters",
    "PBPKModel",
    "PDParameters",
    "Physiology",
    "REFERENCE_BODY_WEIGHT_KG",
]


@dataclass(frozen=True, slots=True)
class Compartment:
    """One perfusion-limited tissue compartment."""

    name: str
    volume_l: float
    blood_flow_l_per_h: float = 0.0
    partition_coefficient: float = 1.0
    inflow_from: str = "plasma"
    outflow_to: str = "plasma"
    receives_absorption: bool = False
    intrinsic_clearance_l_per_h: float = 0.0
    renal_clearance_l_per_h: float = 0.0

    def __post_init__(self) -> None:
        if self.volume_l <= 0.0:
            raise ValueError(f"{self.name}: volume_l must be positive")
        if self.blood_flow_l_per_h < 0.0:
            raise ValueError(f"{self.name}: blood_flow_l_per_h must be non-negative")
        if self.partition_coefficient <= 0.0:
            raise ValueError(f"{self.name}: partition_coefficient must be positive")
        if self.intrinsic_clearance_l_per_h < 0.0 or self.renal_clearance_l_per_h < 0.0:
            raise ValueError(f"{self.name}: clearances must be non-negative")

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> "Compartment":
        return cls(
            name=str(data["name"]),
            volume_l=float(data["volume_l"]),
            blood_flow_l_per_h=float(data.get("blood_flow_l_per_h", 0.0)),
            partition_coefficient=float(data.get("partition_coefficient", 1.0)),
            inflow_from=str(data.get("inflow_from", "plasma")),
            outflow_to=str(data.get("outflow_to", "plasma")),
            receives_absorption=bool(data.get("receives_absorption", False)),
            intrinsic_clearance_l_per_h=float(
                data.get("intrinsic_clearance_l_per_h", 0.0)
            ),
            renal_clearance_l_per_h=float(data.get("renal_clearance_l_per_h", 0.0)),
        )


@dataclass(frozen=True, slots=True)
class DrugParameters:
    """Compound-specific parameters."""

    name: str = "model compound"
    fraction_unbound: float = 0.1
    absorption_rate_constant_per_h: float = 1.0
    fraction_absorbed: float = 1.0
    molecular_weight: float = 350.0

    def __post_init__(self) -> None:
        if not 0.0 < self.fraction_unbound <= 1.0:
            raise ValueError("fraction_unbound must lie in (0, 1]")
        if not 0.0 <= self.fraction_absorbed <= 1.0:
            raise ValueError("fraction_absorbed must lie in [0, 1]")
        if self.absorption_rate_constant_per_h < 0.0:
            raise ValueError("absorption_rate_constant_per_h must be non-negative")

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> "DrugParameters":
        return cls(
            name=str(data.get("name", "model compound")),
            fraction_unbound=float(data.get("fraction_unbound", 0.1)),
            absorption_rate_constant_per_h=float(
                data.get("absorption_rate_constant_per_h", 1.0)
            ),
            fraction_absorbed=float(data.get("fraction_absorbed", 1.0)),
            molecular_weight=float(data.get("molecular_weight", 350.0)),
        )


@dataclass(frozen=True, slots=True)
class Physiology:
    """Subject-level physiology used for covariate scaling."""

    body_weight_kg: float = REFERENCE_BODY_WEIGHT_KG
    renal_function: float = 1.0

    def __post_init__(self) -> None:
        if self.body_weight_kg <= 0.0:
            raise ValueError("body_weight_kg must be positive")
        if self.renal_function < 0.0:
            raise ValueError("renal_function must be non-negative")

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> "Physiology":
        return cls(
            body_weight_kg=float(data.get("body_weight_kg", REFERENCE_BODY_WEIGHT_KG)),
            renal_function=float(data.get("renal_function", 1.0)),
        )


@dataclass(frozen=True, slots=True)
class PDParameters:
    """Default pharmacodynamic parameters shipped with a model definition."""

    baseline_effect: float = 0.0
    maximum_effect: float = 100.0
    ec50_mg_per_l: float = 1.0
    hill_coefficient: float = 1.0
    effect_compartment_ke0_per_h: float = 0.3
    target_kd_mg_per_l: float = 1.0
    engagement_threshold: float = 0.5

    def __post_init__(self) -> None:
        if self.ec50_mg_per_l <= 0.0:
            raise ValueError("ec50_mg_per_l must be positive")
        if self.hill_coefficient <= 0.0:
            raise ValueError("hill_coefficient must be positive")
        if self.effect_compartment_ke0_per_h <= 0.0:
            raise ValueError("effect_compartment_ke0_per_h must be positive")
        if self.target_kd_mg_per_l <= 0.0:
            raise ValueError("target_kd_mg_per_l must be positive")

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> "PDParameters":
        return cls(
            baseline_effect=float(data.get("baseline_effect", 0.0)),
            maximum_effect=float(data.get("maximum_effect", 100.0)),
            ec50_mg_per_l=float(data.get("ec50_mg_per_l", 1.0)),
            hill_coefficient=float(data.get("hill_coefficient", 1.0)),
            effect_compartment_ke0_per_h=float(
                data.get("effect_compartment_ke0_per_h", 0.3)
            ),
            target_kd_mg_per_l=float(data.get("target_kd_mg_per_l", 1.0)),
            engagement_threshold=float(data.get("engagement_threshold", 0.5)),
        )


@dataclass(frozen=True, slots=True)
class PBPKModel:
    """A complete, validated PBPK model definition."""

    name: str
    central_name: str
    central_volume_l: float
    compartments: tuple[Compartment, ...] = ()
    systemic_clearance_l_per_h: float = 0.0
    depot_name: str = "gut_lumen"
    drug: DrugParameters = field(default_factory=DrugParameters)
    physiology: Physiology = field(default_factory=Physiology)
    pd: PDParameters = field(default_factory=PDParameters)
    description: str = ""

    def __post_init__(self) -> None:
        if self.central_volume_l <= 0.0:
            raise ValueError("central_volume_l must be positive")
        if self.systemic_clearance_l_per_h < 0.0:
            raise ValueError("systemic_clearance_l_per_h must be non-negative")

        names = [c.name for c in self.compartments]
        if len(set(names)) != len(names):
            raise ValueError("compartment names must be unique")
        if self.central_name in names:
            raise ValueError("a compartment may not reuse the central name")

        known = set(names) | {self.central_name}
        for compartment in self.compartments:
            if compartment.inflow_from not in known:
                raise ValueError(
                    f"{compartment.name}: unknown inflow_from "
                    f"{compartment.inflow_from!r}"
                )
            if compartment.outflow_to not in known:
                raise ValueError(
                    f"{compartment.name}: unknown outflow_to "
                    f"{compartment.outflow_to!r}"
                )

        if sum(1 for c in self.compartments if c.receives_absorption) > 1:
            raise ValueError("at most one compartment may receive oral absorption")

    # ---------------------------------------------------------------- loading

    @classmethod
    def from_mapping(cls, data: Mapping[str, Any]) -> "PBPKModel":
        central = data["central"]
        return cls(
            name=str(data.get("name", "unnamed model")),
            central_name=str(central.get("name", "plasma")),
            central_volume_l=float(central["volume_l"]),
            systemic_clearance_l_per_h=float(
                central.get("systemic_clearance_l_per_h", 0.0)
            ),
            compartments=tuple(
                Compartment.from_mapping(item)
                for item in data.get("compartments", ()) or ()
            ),
            depot_name=str(data.get("absorption", {}).get("name", "gut_lumen")),
            drug=DrugParameters.from_mapping(data.get("drug", {})),
            physiology=Physiology.from_mapping(data.get("physiology", {})),
            pd=PDParameters.from_mapping(data.get("pd", {})),
            description=str(data.get("description", "")),
        )

    @classmethod
    def from_file(cls, path: str | Path | None = None) -> "PBPKModel":
        """Load a model definition from JSON (or YAML when PyYAML is present)."""
        return cls.from_mapping(
            load_config(Path(path) if path is not None else DEFAULT_MODEL_CONFIG)
        )

    # --------------------------------------------------------------- topology

    @property
    def state_names(self) -> tuple[str, ...]:
        """Ordered ODE state names, including the depot and the mass sink."""
        return (
            (self.depot_name, self.central_name)
            + tuple(c.name for c in self.compartments)
            + ("cumulative_eliminated",)
        )

    @property
    def n_states(self) -> int:
        return len(self.state_names)

    def compartment(self, name: str) -> Compartment:
        for compartment in self.compartments:
            if compartment.name == name:
                return compartment
        raise KeyError(f"unknown compartment {name!r}")

    def outflow_blood_flow(self, name: str) -> float:
        """Total blood flow leaving a compartment (own supply plus tributaries)."""
        compartment = self.compartment(name)
        tributaries = sum(
            c.blood_flow_l_per_h for c in self.compartments if c.outflow_to == name
        )
        return float(compartment.blood_flow_l_per_h + tributaries)

    def hepatic_extraction_ratio(self, liver_name: str = "liver") -> float:
        """Well-stirred extraction ratio ``fu*CLint / (Q + fu*CLint)``.

        Reference: Rowland, Benet and Graham (1973) and Wilkinson and Shand
        (1975) for the well-stirred (venous equilibrium) liver model.
        """
        liver = self.compartment(liver_name)
        q = self.outflow_blood_flow(liver_name)
        cl_u = self.drug.fraction_unbound * liver.intrinsic_clearance_l_per_h
        if q + cl_u == 0.0:
            return 0.0
        return float(cl_u / (q + cl_u))

    def oral_bioavailability(self, liver_name: str = "liver") -> float:
        """Predicted ``F = Fa * (1 - E_h)`` for a first-pass liver."""
        try:
            extraction = self.hepatic_extraction_ratio(liver_name)
        except KeyError:
            extraction = 0.0
        return float(self.drug.fraction_absorbed * (1.0 - extraction))

    # ------------------------------------------------------- covariate models

    def with_covariates(
        self, body_weight_kg: float | None = None, renal_function: float | None = None
    ) -> "PBPKModel":
        """Return a copy rescaled for body weight and renal function.

        Volumes scale linearly with body weight and flows/clearances scale with
        body weight to the power 0.75, the conventional allometric exponents.
        Renal clearance is multiplied by the relative renal function.
        """
        weight = (
            float(body_weight_kg)
            if body_weight_kg is not None
            else self.physiology.body_weight_kg
        )
        renal = (
            float(renal_function)
            if renal_function is not None
            else self.physiology.renal_function
        )
        if weight <= 0.0:
            raise ValueError("body_weight_kg must be positive")
        if renal < 0.0:
            raise ValueError("renal_function must be non-negative")

        ratio = weight / REFERENCE_BODY_WEIGHT_KG
        v_scale = ratio**ALLOMETRIC_VOLUME_EXPONENT
        q_scale = ratio**ALLOMETRIC_FLOW_EXPONENT

        scaled = tuple(
            replace(
                compartment,
                volume_l=compartment.volume_l * v_scale,
                blood_flow_l_per_h=compartment.blood_flow_l_per_h * q_scale,
                intrinsic_clearance_l_per_h=(
                    compartment.intrinsic_clearance_l_per_h * q_scale
                ),
                renal_clearance_l_per_h=(
                    compartment.renal_clearance_l_per_h * q_scale * renal
                ),
            )
            for compartment in self.compartments
        )
        return replace(
            self,
            central_volume_l=self.central_volume_l * v_scale,
            systemic_clearance_l_per_h=self.systemic_clearance_l_per_h * q_scale,
            compartments=scaled,
            physiology=Physiology(body_weight_kg=weight, renal_function=renal),
        )

    def with_parameter_multipliers(
        self, multipliers: Mapping[str, float]
    ) -> "PBPKModel":
        """Return a copy with named parameters multiplied.

        Supported keys: ``central_volume``, ``systemic_clearance``,
        ``absorption_rate_constant``, ``fraction_unbound``, and
        ``<compartment>.<field>`` for ``volume``, ``blood_flow``,
        ``partition_coefficient``, ``intrinsic_clearance`` and
        ``renal_clearance``.
        """
        field_map = {
            "volume": "volume_l",
            "blood_flow": "blood_flow_l_per_h",
            "partition_coefficient": "partition_coefficient",
            "intrinsic_clearance": "intrinsic_clearance_l_per_h",
            "renal_clearance": "renal_clearance_l_per_h",
        }

        central_volume = self.central_volume_l
        systemic_cl = self.systemic_clearance_l_per_h
        drug = self.drug
        updates: dict[str, dict[str, float]] = {}

        for key, factor in multipliers.items():
            value = float(factor)
            if value <= 0.0:
                raise ValueError(f"multiplier for {key!r} must be positive")
            if key == "central_volume":
                central_volume *= value
            elif key == "systemic_clearance":
                systemic_cl *= value
            elif key == "absorption_rate_constant":
                drug = replace(
                    drug,
                    absorption_rate_constant_per_h=(
                        drug.absorption_rate_constant_per_h * value
                    ),
                )
            elif key == "fraction_unbound":
                drug = replace(
                    drug,
                    fraction_unbound=min(1.0, drug.fraction_unbound * value),
                )
            elif "." in key:
                target, attribute = key.split(".", 1)
                if attribute not in field_map:
                    raise KeyError(f"unknown compartment parameter {key!r}")
                updates.setdefault(target, {})[field_map[attribute]] = value
            else:
                raise KeyError(f"unknown parameter {key!r}")

        known = {c.name for c in self.compartments}
        unknown = set(updates) - known
        if unknown:
            raise KeyError(f"unknown compartment(s): {sorted(unknown)}")

        compartments = tuple(
            replace(
                compartment,
                **{
                    attribute: getattr(compartment, attribute) * factor
                    for attribute, factor in updates.get(compartment.name, {}).items()
                },
            )
            for compartment in self.compartments
        )
        return replace(
            self,
            central_volume_l=central_volume,
            systemic_clearance_l_per_h=systemic_cl,
            compartments=compartments,
            drug=drug,
        )
