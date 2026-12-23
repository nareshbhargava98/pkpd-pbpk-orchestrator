"""Non-compartmental pharmacokinetic analysis.

All quantities follow the standard definitions used in regulatory-style NCA
(Gibaldi and Perrier, *Pharmacokinetics*, 2nd ed., 1982):

* ``AUC`` by the linear trapezoidal rule.
* ``lambda_z`` by unweighted linear regression of ``ln C`` against time over
  the terminal phase, and ``t_half = ln(2) / lambda_z``.
* ``AUC_inf = AUC_last + C_last / lambda_z`` (extrapolation to infinity).
* ``CL = F * Dose / AUC_inf`` for a single dose, and the steady-state form
  ``CL = F * Dose / AUC_tau`` when a complete final dosing interval is
  available; ``Vz = CL / lambda_z``.
* Accumulation ratio from the superposition principle,
  ``R = 1 / (1 - exp(-lambda_z * tau))``, compared against the simulated
  ratio of steady-state to first-interval exposure.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass

import numpy as np

__all__ = [
    "NCAResult",
    "accumulation_ratio_closed_form",
    "auc_trapezoid",
    "non_compartmental_analysis",
    "terminal_slope",
]


def auc_trapezoid(
    time_h: np.ndarray, concentration: np.ndarray, start: float | None = None, end: float | None = None
) -> float:
    """Linear trapezoidal AUC over an optional ``[start, end]`` window.

    The window endpoints are included by linear interpolation when they do not
    coincide with a grid point. A profile may carry two samples at a dose time
    (pre-dose and post-dose); the post-dose value opens a window and the
    pre-dose value closes it, which is the convention used for interval AUC.
    """
    t = np.asarray(time_h, dtype=np.float64)
    c = np.asarray(concentration, dtype=np.float64)
    if t.shape != c.shape:
        raise ValueError("time and concentration must have the same shape")
    if t.size < 2:
        raise ValueError("at least two points are required")

    lo = float(t[0]) if start is None else float(start)
    hi = float(t[-1]) if end is None else float(end)
    if hi <= lo:
        raise ValueError("end must be greater than start")

    at_lo = np.flatnonzero(t == lo)
    at_hi = np.flatnonzero(t == hi)
    c_lo = float(c[at_lo[-1]]) if at_lo.size else float(np.interp(lo, t, c))
    c_hi = float(c[at_hi[0]]) if at_hi.size else float(np.interp(hi, t, c))

    inside = (t > lo) & (t < hi)
    t_window = np.concatenate([[lo], t[inside], [hi]])
    c_window = np.concatenate([[c_lo], c[inside], [c_hi]])
    return float(np.trapezoid(c_window, t_window))


def terminal_slope(
    time_h: np.ndarray, concentration: np.ndarray, n_points: int | None = None
) -> tuple[float, float]:
    """Return ``(lambda_z, r_squared)`` from the terminal log-linear phase.

    Points are taken after the observed maximum; the regression uses the last
    ``n_points`` strictly positive concentrations (default: the best window of
    at least three points, chosen by adjusted goodness of fit).
    """
    t = np.asarray(time_h, dtype=np.float64)
    c = np.asarray(concentration, dtype=np.float64)

    peak = int(np.argmax(c))
    t_tail, c_tail = t[peak:], c[peak:]
    # Discard points that have decayed into solver round-off, otherwise the
    # regression fits numerical noise rather than the terminal phase.
    floor = float(np.max(c)) * 1e-6
    usable = c_tail > max(floor, 0.0)
    t_tail, c_tail = t_tail[usable], c_tail[usable]
    if t_tail.size < 3:
        raise ValueError("not enough terminal points to estimate lambda_z")

    log_c = np.log(c_tail)

    def _fit(k: int) -> tuple[float, float]:
        x, y = t_tail[-k:], log_c[-k:]
        slope, intercept = np.polyfit(x, y, 1)
        predicted = slope * x + intercept
        ss_res = float(np.sum((y - predicted) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 1.0
        return float(-slope), float(r2)

    if n_points is not None:
        if n_points < 3:
            raise ValueError("n_points must be at least 3")
        return _fit(min(int(n_points), t_tail.size))

    candidates = [
        (_fit(k), k) for k in range(3, min(t_tail.size, 60) + 1)
    ]
    best = max(candidates, key=lambda item: item[0][1])
    return best[0]


def accumulation_ratio_closed_form(lambda_z: float, interval_h: float) -> float:
    """Superposition accumulation ratio ``1 / (1 - exp(-lambda_z * tau))``."""
    if lambda_z <= 0.0:
        raise ValueError("lambda_z must be positive")
    if interval_h <= 0.0:
        raise ValueError("interval_h must be positive")
    return float(1.0 / (1.0 - math.exp(-lambda_z * interval_h)))


@dataclass(frozen=True, slots=True)
class NCAResult:
    """Derived PK parameters for one simulated profile."""

    cmax_mg_per_l: float
    tmax_h: float
    auc_last_mg_h_per_l: float
    auc_inf_mg_h_per_l: float
    lambda_z_per_h: float
    half_life_h: float
    r_squared: float
    clearance_l_per_h: float
    volume_of_distribution_l: float
    dose_mg: float
    bioavailability_assumed: float
    accumulation_ratio: float | None = None
    accumulation_ratio_closed_form: float | None = None
    cmin_ss_mg_per_l: float | None = None
    cavg_ss_mg_per_l: float | None = None
    auc_tau_ss_mg_h_per_l: float | None = None

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def non_compartmental_analysis(
    time_h: np.ndarray,
    concentration: np.ndarray,
    dose_mg: float,
    bioavailability: float = 1.0,
    interval_h: float | None = None,
    n_doses: int = 1,
) -> NCAResult:
    """Run NCA on a simulated plasma profile.

    When ``interval_h`` is supplied together with ``n_doses > 1``, the
    accumulation ratio is computed as ``AUC`` over the final dosing interval
    divided by ``AUC`` over the first, and is reported next to the
    superposition closed form.
    """
    t = np.asarray(time_h, dtype=np.float64)
    c = np.asarray(concentration, dtype=np.float64)
    if dose_mg <= 0.0:
        raise ValueError("dose_mg must be positive")
    if not 0.0 < bioavailability <= 1.0:
        raise ValueError("bioavailability must lie in (0, 1]")

    peak = int(np.argmax(c))
    lambda_z, r_squared = terminal_slope(t, c)

    auc_last = auc_trapezoid(t, c)
    auc_inf = auc_last + float(c[-1]) / lambda_z

    ratio: float | None = None
    closed_form: float | None = None
    cmin_ss: float | None = None
    cavg_ss: float | None = None
    auc_tau_ss: float | None = None

    if interval_h is not None and n_doses > 1:
        tau = float(interval_h)
        last_start = (n_doses - 1) * tau
        last_end = min(last_start + tau, float(t[-1]))
        if last_end > last_start and tau <= float(t[-1]):
            auc_first = auc_trapezoid(t, c, 0.0, tau)
            auc_tau_ss = auc_trapezoid(t, c, last_start, last_end)
            if auc_first > 0.0:
                ratio = float(auc_tau_ss / auc_first)
            closed_form = accumulation_ratio_closed_form(lambda_z, tau)
            window = (t >= last_start) & (t <= last_end)
            if np.any(window):
                cmin_ss = float(np.min(c[window]))
            cavg_ss = float(auc_tau_ss / (last_end - last_start))

    # At steady state the standard estimator is CL/F = Dose / AUC_tau;
    # for a single dose it is CL/F = Dose / AUC_inf.
    reference_auc = auc_tau_ss if auc_tau_ss else auc_inf
    clearance = bioavailability * dose_mg / reference_auc
    volume = clearance / lambda_z

    return NCAResult(
        cmax_mg_per_l=float(c[peak]),
        tmax_h=float(t[peak]),
        auc_last_mg_h_per_l=float(auc_last),
        auc_inf_mg_h_per_l=float(auc_inf),
        lambda_z_per_h=float(lambda_z),
        half_life_h=float(math.log(2.0) / lambda_z),
        r_squared=float(r_squared),
        clearance_l_per_h=float(clearance),
        volume_of_distribution_l=float(volume),
        dose_mg=float(dose_mg),
        bioavailability_assumed=float(bioavailability),
        accumulation_ratio=ratio,
        accumulation_ratio_closed_form=closed_form,
        cmin_ss_mg_per_l=cmin_ss,
        cavg_ss_mg_per_l=cavg_ss,
        auc_tau_ss_mg_h_per_l=auc_tau_ss,
    )
