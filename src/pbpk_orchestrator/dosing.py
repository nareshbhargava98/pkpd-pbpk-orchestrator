"""Dosing regimen engine.

Supported routes
----------------
``iv_bolus``
    Instantaneous input into the central compartment.
``iv_infusion``
    Zero-order input into the central compartment over a finite duration.
``oral``
    Instantaneous input into the absorption depot, from which drug enters the
    gut wall by a first-order process at rate ``ka`` with extent ``Fa``.

Multiple dosing is expressed as ``n_doses`` administrations separated by a
fixed interval ``tau``, which is the standard chronic-dosing idealisation
behind the superposition principle (Gibaldi and Perrier, *Pharmacokinetics*,
2nd ed., 1982).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Literal

import numpy as np

Route = Literal["iv_bolus", "iv_infusion", "oral"]

__all__ = ["DoseEvent", "DosingRegimen", "Route"]


@dataclass(frozen=True, slots=True)
class DoseEvent:
    """A single administration."""

    time_h: float
    amount_mg: float
    route: Route = "iv_bolus"
    duration_h: float = 0.0

    def __post_init__(self) -> None:
        if self.time_h < 0.0:
            raise ValueError("dose time must be non-negative")
        if self.amount_mg <= 0.0:
            raise ValueError("dose amount must be positive")
        if self.route not in ("iv_bolus", "iv_infusion", "oral"):
            raise ValueError(f"unsupported route {self.route!r}")
        if self.route == "iv_infusion" and self.duration_h <= 0.0:
            raise ValueError("an infusion requires a positive duration_h")
        if self.route != "iv_infusion" and self.duration_h != 0.0:
            raise ValueError("duration_h is only meaningful for iv_infusion")

    @property
    def rate_mg_per_h(self) -> float:
        """Zero-order input rate; zero for instantaneous routes."""
        return self.amount_mg / self.duration_h if self.route == "iv_infusion" else 0.0

    @property
    def end_time_h(self) -> float:
        return self.time_h + self.duration_h


@dataclass(frozen=True, slots=True)
class DosingRegimen:
    """An ordered collection of dose events."""

    doses: tuple[DoseEvent, ...]
    interval_h: float | None = None
    label: str = ""

    def __post_init__(self) -> None:
        if not self.doses:
            raise ValueError("a regimen must contain at least one dose")
        if self.interval_h is not None and self.interval_h <= 0.0:
            raise ValueError("interval_h must be positive")
        object.__setattr__(
            self, "doses", tuple(sorted(self.doses, key=lambda d: d.time_h))
        )
        times = [d.time_h for d in self.doses]
        if len(set(times)) != len(times):
            raise ValueError("two doses cannot be scheduled at the same time")

    # ------------------------------------------------------------ constructors

    @classmethod
    def iv_bolus(
        cls,
        dose_mg: float,
        n_doses: int = 1,
        interval_h: float = 24.0,
        start_h: float = 0.0,
    ) -> "DosingRegimen":
        """Build an IV bolus regimen."""
        return cls(
            doses=tuple(
                DoseEvent(start_h + i * interval_h, dose_mg, "iv_bolus")
                for i in range(_validated_n(n_doses))
            ),
            interval_h=interval_h if n_doses > 1 else None,
            label=f"IV bolus {dose_mg:g} mg x {n_doses}"
            + (f" q{interval_h:g}h" if n_doses > 1 else ""),
        )

    @classmethod
    def iv_infusion(
        cls,
        dose_mg: float,
        duration_h: float,
        n_doses: int = 1,
        interval_h: float = 24.0,
        start_h: float = 0.0,
    ) -> "DosingRegimen":
        """Build a zero-order IV infusion regimen."""
        if duration_h <= 0.0:
            raise ValueError("duration_h must be positive")
        n = _validated_n(n_doses)
        if n > 1 and duration_h > interval_h:
            raise ValueError("infusion duration cannot exceed the dosing interval")
        return cls(
            doses=tuple(
                DoseEvent(start_h + i * interval_h, dose_mg, "iv_infusion", duration_h)
                for i in range(n)
            ),
            interval_h=interval_h if n > 1 else None,
            label=f"IV infusion {dose_mg:g} mg over {duration_h:g} h x {n}"
            + (f" q{interval_h:g}h" if n > 1 else ""),
        )

    @classmethod
    def oral(
        cls,
        dose_mg: float,
        n_doses: int = 1,
        interval_h: float = 24.0,
        start_h: float = 0.0,
    ) -> "DosingRegimen":
        """Build an oral regimen (single or multiple dosing)."""
        n = _validated_n(n_doses)
        return cls(
            doses=tuple(
                DoseEvent(start_h + i * interval_h, dose_mg, "oral") for i in range(n)
            ),
            interval_h=interval_h if n > 1 else None,
            label=f"Oral {dose_mg:g} mg x {n}"
            + (f" q{interval_h:g}h" if n > 1 else ""),
        )

    # -------------------------------------------------------------- behaviour

    @property
    def total_dose_mg(self) -> float:
        return float(sum(dose.amount_mg for dose in self.doses))

    @property
    def n_doses(self) -> int:
        return len(self.doses)

    @property
    def is_multiple_dose(self) -> bool:
        return self.n_doses > 1 and self.interval_h is not None

    @property
    def routes(self) -> set[str]:
        return {dose.route for dose in self.doses}

    def scaled(self, factor: float) -> "DosingRegimen":
        """Return the same schedule with every amount multiplied by ``factor``."""
        if factor <= 0.0:
            raise ValueError("factor must be positive")
        return DosingRegimen(
            doses=tuple(
                DoseEvent(d.time_h, d.amount_mg * factor, d.route, d.duration_h)
                for d in self.doses
            ),
            interval_h=self.interval_h,
            label=f"{self.label} (x{factor:g})",
        )

    def infusion_rate(self, time_h: float) -> float:
        """Total zero-order input rate (mg/h) active at ``time_h``."""
        return float(
            sum(
                dose.rate_mg_per_h
                for dose in self.doses
                if dose.route == "iv_infusion"
                and dose.time_h <= time_h < dose.end_time_h
            )
        )

    def instantaneous_doses(self, time_h: float, tol: float = 1e-12) -> list[DoseEvent]:
        """Bolus/oral doses administered at ``time_h``."""
        return [
            dose
            for dose in self.doses
            if dose.route in ("iv_bolus", "oral") and abs(dose.time_h - time_h) <= tol
        ]

    def breakpoints(self, duration_h: float) -> np.ndarray:
        """Times at which the input function is discontinuous."""
        marks: set[float] = {0.0, float(duration_h)}
        for dose in self.doses:
            if dose.time_h <= duration_h:
                marks.add(float(dose.time_h))
            if dose.route == "iv_infusion" and dose.end_time_h <= duration_h:
                marks.add(float(dose.end_time_h))
        return np.array(sorted(marks), dtype=np.float64)

    def __iter__(self) -> Iterable[DoseEvent]:  # pragma: no cover - trivial
        return iter(self.doses)


def _validated_n(n_doses: int) -> int:
    if n_doses < 1:
        raise ValueError("n_doses must be at least 1")
    return int(n_doses)
