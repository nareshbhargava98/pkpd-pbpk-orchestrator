"""PBPK ODE assembly and integration with :func:`scipy.integrate.solve_ivp`.

The right-hand side is built from the declarative model definition, so adding
or removing a tissue is a configuration change rather than a code change.

State vector
------------
``[depot, central, *tissues, cumulative_eliminated]`` in milligrams. The final
state accumulates eliminated drug so that mass balance can be asserted
directly: ``depot + central + tissues + eliminated == total dose given``.

Mass transfer
-------------
For every perfusion-limited tissue ``t`` (Rowland, Benet and Graham, 1973;
Wilkinson and Shand, 1975):

``dA_t/dt = Q_in * C_in - Q_out * C_t/(V_t * Kp_t) * V_t ... ``

written in the code as amounts, with the emergent (venous) concentration
``C_t / Kp_t``. Elimination from a tissue acts on the unbound emergent
concentration, ``CL_int * fu * C_t / Kp_t``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from scipy.integrate import solve_ivp

from pbpk_orchestrator.dosing import DosingRegimen
from pbpk_orchestrator.model_spec import PBPKModel

__all__ = ["SimulationResult", "build_rhs", "simulate"]


@dataclass(frozen=True, slots=True)
class SimulationResult:
    """Simulated amounts and concentrations on a common time grid."""

    time_h: np.ndarray
    amounts_mg: np.ndarray
    state_names: tuple[str, ...]
    model: PBPKModel
    regimen: DosingRegimen

    def amount(self, name: str) -> np.ndarray:
        """Amount (mg) in a named state over time."""
        return self.amounts_mg[:, self.state_names.index(name)]

    def concentration(self, name: str) -> np.ndarray:
        """Tissue concentration (mg/L) for the central or a tissue compartment."""
        if name == self.model.central_name:
            return self.amount(name) / self.model.central_volume_l
        return self.amount(name) / self.model.compartment(name).volume_l

    @property
    def plasma_concentration(self) -> np.ndarray:
        """Central (plasma) concentration in mg/L."""
        return self.concentration(self.model.central_name)

    @property
    def eliminated_mg(self) -> np.ndarray:
        return self.amount("cumulative_eliminated")

    @property
    def total_in_body_mg(self) -> np.ndarray:
        """Drug present in depot plus all distribution compartments."""
        indices = [
            self.state_names.index(name)
            for name in self.state_names
            if name != "cumulative_eliminated"
        ]
        return self.amounts_mg[:, indices].sum(axis=1)

    def mass_balance_error(self) -> float:
        """Largest absolute deviation from administered mass (mg)."""
        t = self.time_h
        administered = np.empty_like(t)
        for i, time in enumerate(t):
            # A dose time carries both a pre-dose and a post-dose sample; the
            # first of the pair is reported before the dose is administered.
            pre_dose = i + 1 < t.size and t[i + 1] == time
            administered[i] = _administered_by(self.regimen, float(time), not pre_dose)
        total = self.total_in_body_mg + self.eliminated_mg
        return float(np.max(np.abs(total - administered)))


def _administered_by(
    regimen: DosingRegimen, time_h: float, inclusive: bool = True
) -> float:
    """Cumulative mass administered up to ``time_h``.

    With ``inclusive`` set, a dose scheduled exactly at ``time_h`` counts as
    already given.
    """
    total = 0.0
    tolerance = 1e-12 if inclusive else -1e-12
    for dose in regimen.doses:
        if dose.route == "iv_infusion":
            delivered = np.clip(time_h - dose.time_h, 0.0, dose.duration_h)
            total += dose.rate_mg_per_h * float(delivered)
        elif dose.time_h <= time_h + tolerance:
            total += dose.amount_mg
    return float(total)


def build_rhs(
    model: PBPKModel, regimen: DosingRegimen
) -> Callable[[float, np.ndarray], np.ndarray]:
    """Assemble the ODE right-hand side for a model/regimen pair."""
    names = model.state_names
    index = {name: i for i, name in enumerate(names)}
    depot_idx = index[model.depot_name]
    central_idx = index[model.central_name]
    sink_idx = index["cumulative_eliminated"]

    fu = model.drug.fraction_unbound
    ka = model.drug.absorption_rate_constant_per_h
    fa = model.drug.fraction_absorbed
    v_central = model.central_volume_l
    cl_systemic = model.systemic_clearance_l_per_h

    tissues = model.compartments
    tissue_idx = np.array([index[c.name] for c in tissues], dtype=np.int64)
    volumes = np.array([c.volume_l for c in tissues], dtype=np.float64)
    kps = np.array([c.partition_coefficient for c in tissues], dtype=np.float64)
    q_in = np.array([c.blood_flow_l_per_h for c in tissues], dtype=np.float64)
    q_out = np.array(
        [model.outflow_blood_flow(c.name) for c in tissues], dtype=np.float64
    )
    cl_tissue = np.array(
        [
            fu * (c.intrinsic_clearance_l_per_h + c.renal_clearance_l_per_h)
            for c in tissues
        ],
        dtype=np.float64,
    )

    name_to_pos = {c.name: i for i, c in enumerate(tissues)}
    inflow_source = np.array(
        [-1 if c.inflow_from == model.central_name else name_to_pos[c.inflow_from] for c in tissues],
        dtype=np.int64,
    )
    outflow_target = np.array(
        [-1 if c.outflow_to == model.central_name else name_to_pos[c.outflow_to] for c in tissues],
        dtype=np.int64,
    )
    absorption_target = next(
        (i for i, c in enumerate(tissues) if c.receives_absorption), -1
    )

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        dydt = np.zeros_like(y)

        amounts = y[tissue_idx]
        c_emergent = amounts / (volumes * kps)
        c_central = y[central_idx] / v_central

        absorption = ka * fa * y[depot_idx]
        dydt[depot_idx] = -ka * y[depot_idx]
        # The non-absorbed fraction never enters the body and is booked as loss.
        dydt[sink_idx] += ka * (1.0 - fa) * y[depot_idx]

        inflow_conc = np.where(inflow_source < 0, c_central, c_emergent[inflow_source])
        inflow = q_in * inflow_conc
        outflow = q_out * c_emergent
        elimination = cl_tissue * c_emergent

        dydt[tissue_idx] = inflow - outflow - elimination
        dydt[sink_idx] += float(np.sum(elimination))

        if absorption_target >= 0:
            dydt[tissue_idx[absorption_target]] += absorption
        else:
            dydt[central_idx] += absorption

        central_change = regimen.infusion_rate(t)
        central_change -= float(np.sum(q_in[inflow_source < 0])) * c_central
        central_change += float(np.sum(outflow[outflow_target < 0]))
        central_change -= cl_systemic * c_central

        np_outflow_targets = np.flatnonzero(outflow_target >= 0)
        for position in np_outflow_targets:
            dydt[tissue_idx[outflow_target[position]]] += outflow[position]

        dydt[central_idx] += central_change
        dydt[sink_idx] += cl_systemic * c_central
        return dydt

    return rhs


def _refinement_offsets(span_h: float, n: int) -> np.ndarray:
    """Log-spaced offsets used to resolve the fast phase after an input change.

    A PBPK plasma compartment equilibrates with the tissues on a timescale of
    minutes, so a uniform grid badly over-estimates the trapezoidal AUC right
    after a bolus. Adding log-spaced samples keeps the quadrature accurate
    without inflating the whole grid.
    """
    if span_h <= 0.0 or n <= 0:
        return np.empty(0, dtype=np.float64)
    upper = min(1.0, span_h)
    return np.geomspace(1e-5, upper, n)


def simulate(
    model: PBPKModel,
    regimen: DosingRegimen,
    duration_h: float,
    n_points: int = 2001,
    rtol: float = 1e-9,
    atol: float = 1e-12,
    method: str = "LSODA",
    refine_after_input: int = 60,
) -> SimulationResult:
    """Integrate the PBPK system over ``[0, duration_h]``.

    Integration is split at every input discontinuity (dose times, infusion
    start and stop) so that the solver never has to step across a jump, and
    the output grid is refined logarithmically after each discontinuity so
    that trapezoidal AUC remains accurate through the distribution phase.
    """
    if duration_h <= 0.0:
        raise ValueError("duration_h must be positive")
    if n_points < 2:
        raise ValueError("n_points must be at least 2")

    rhs = build_rhs(model, regimen)
    names = model.state_names
    index = {name: i for i, name in enumerate(names)}

    breakpoints = regimen.breakpoints(duration_h)
    pieces = [np.linspace(0.0, duration_h, n_points), breakpoints]
    for start, stop in zip(breakpoints[:-1], breakpoints[1:], strict=True):
        pieces.append(start + _refinement_offsets(stop - start, refine_after_input))
    grid = np.unique(np.concatenate(pieces))
    grid = grid[grid <= duration_h]

    y = np.zeros(model.n_states, dtype=np.float64)
    times: list[np.ndarray] = []
    states: list[np.ndarray] = []

    for start, stop in zip(breakpoints[:-1], breakpoints[1:], strict=True):
        applied = regimen.instantaneous_doses(start)
        dose_at_start = bool(applied)
        for dose in applied:
            target = index[model.central_name if dose.route == "iv_bolus" else model.depot_name]
            y[target] += dose.amount_mg

        segment_times = grid[(grid >= start) & (grid <= stop)]
        if segment_times.size == 0 or segment_times[0] > start:
            segment_times = np.concatenate([[start], segment_times])
        if segment_times[-1] < stop:
            segment_times = np.concatenate([segment_times, [stop]])

        solution = solve_ivp(
            rhs,
            (float(start), float(stop)),
            y,
            t_eval=segment_times,
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=False,
        )
        if not solution.success:  # pragma: no cover - solver failure guard
            raise RuntimeError(f"integration failed: {solution.message}")

        y = solution.y[:, -1].copy()
        segment_t = solution.t
        segment_y = solution.y.T

        # At an interior dose time both the pre-dose sample (end of the
        # previous segment) and the post-dose sample (start of this one) are
        # reported; elsewhere the shared boundary sample is emitted once.
        if times and not dose_at_start:
            segment_t, segment_y = segment_t[1:], segment_y[1:]

        if segment_t.size:
            times.append(segment_t)
            states.append(segment_y)

    # Doses scheduled exactly at the end of the horizon still count as given.
    for dose in regimen.instantaneous_doses(float(breakpoints[-1])):
        target = index[model.central_name if dose.route == "iv_bolus" else model.depot_name]
        states[-1][-1, target] += dose.amount_mg

    return SimulationResult(
        time_h=np.concatenate(times),
        amounts_mg=np.vstack(states),
        state_names=names,
        model=model,
        regimen=regimen,
    )
