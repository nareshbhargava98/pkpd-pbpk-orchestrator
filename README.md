# Pharmacometrics | Does the simulation balance?

Compare the recorded mass balance error with the repository’s numerical tolerance.

[![Tolerance (mg): 1e-06 · Absolute error (mg): 1.14e-13](media/review.gif)](media/showcase.mp4)

**1.14e-13 mg compared with a limit of 1e-06 mg** · Tolerance (mg): 1e-06 · Absolute error (mg): 1.14e-13

The reported discrepancy falls below the numerical tolerance. This checks the accounting in one simulation. A numerical check cannot establish predictive accuracy or guide dosing.

[See the calculation](SHOWCASE.md) · [Source figures](examples/report-input.json) · [Result](examples/report-result.json) · [HD video](media/showcase.mp4) · [Still image](media/showcase-poster.png)

Run `python -m agents.report` locally or [check an answer from Claude or ChatGPT](SHOWCASE.md#check-a-claude-or-chatgpt-answer).
[Agents](AGENTS.md) · [Skill library](SKILLS.md) · [Report skill](skills/check-report/SKILL.md)

Synthetic project example or software check. The 3D artwork is illustrative. Research and education only.

## Original toolkit: pkpd-pbpk-orchestrator
<!-- review-end -->

[![Python](https://img.shields.io/badge/python-3.11%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Status](https://img.shields.io/badge/status-research%20prototype-orange)](#disclaimer)
[![Tests](https://img.shields.io/badge/tests-55%20passing-brightgreen)](tests)
[![Dependencies](https://img.shields.io/badge/runtime-numpy%20%2B%20scipy-lightgrey)](pyproject.toml)

A configurable physiologically based pharmacokinetic (PBPK) and PK/PD
simulation engine. Compartments, flows, partition coefficients, clearances and
pharmacodynamic parameters are declared in a JSON (or YAML) model definition
and solved as a system of ordinary differential equations with
`scipy.integrate.solve_ivp`.

## Problem statement

Most candidate molecules that fail in development fail for reasons that are
visible, in principle, before a human ever takes a dose: the exposure is too
low to engage the target, the clearance is so high that no practical regimen
maintains it, first-pass metabolism destroys the oral route, or the variability
between subjects is wider than the window between effect and toxicity.

Answering those questions requires linking physiology to exposure and exposure
to effect. That is what a PBPK model does: it represents the body as perfused
compartments with measurable volumes and blood flows, so that a change in a
physiological quantity (renal function, body weight, hepatic intrinsic
clearance) propagates to a predicted concentration-time profile rather than to
an abstract rate constant with no interpretation.

This repository implements that chain end to end for a **hypothetical**
compound:

* a multi-compartment PBPK model with gut lumen, gut wall, liver (with
  first-pass metabolism), plasma, kidney and a generic peripheral tissue;
* a dosing engine covering IV bolus, IV infusion, and oral single and multiple
  dosing with accumulation to steady state;
* non-compartmental analysis of the simulated profiles;
* a pharmacodynamic layer with direct sigmoid Emax, an effect compartment that
  reproduces hysteresis, and equilibrium target engagement;
* Monte-Carlo population simulation with log-normal between-subject
  variability and covariate effects;
* one-at-a-time local sensitivity analysis.

It is a teaching and research scaffold, not a validated predictor. See the
[disclaimer](#disclaimer).

## Architecture

```mermaid
flowchart TD
    CFG["model definition<br/>JSON / YAML"] --> SPEC["model_spec<br/>PBPKModel, Compartment,<br/>DrugParameters, PDParameters"]
    REG["dosing<br/>IV bolus / infusion / oral"] --> SIM
    SPEC --> SIM["pbpk.simulate<br/>build_rhs + solve_ivp (LSODA)<br/>breakpoint splitting"]
    SIM --> CONC["concentration-time profiles<br/>plasma + every tissue"]
    CONC --> NCA["nca<br/>Cmax, Tmax, AUC, lambda_z,<br/>t1/2, CL, Vz, R_acc"]
    CONC --> PD["pd_models<br/>sigmoid Emax, effect compartment,<br/>target engagement"]
    SPEC --> POP["population<br/>log-normal random effects<br/>+ allometric covariates"]
    POP --> BANDS["percentile exposure bands"]
    SPEC --> SENS["sensitivity<br/>central-difference elasticities"]
    NCA --> ORCH["orchestrator<br/>AnalysisResult"]
    PD --> ORCH
    BANDS --> ORCH
    SENS --> ORCH
    ORCH --> REP["report / cli<br/>text or JSON"]
```

## Quickstart

```powershell
git clone <local path to this repository>
cd pkpd-pbpk-orchestrator
pip install -e .
python -m pytest -q

# full demonstration: four regimens, population and sensitivity analysis
pbpk-run                      # or: python main.py

# a single regimen, machine-readable
pbpk-run --regimen oral --dose 100 --n-doses 10 --interval 12 `
         --duration 168 --subjects 0 --format json --out run.json
```

Useful flags: `--model` (alternative model definition), `--regimen`
(`demo`, `iv_bolus`, `iv_infusion`, `oral`), `--infusion-duration`,
`--subjects` (0 disables the population run), `--seed`, `--no-sensitivity`,
`--format`, `--out`.

The package runs on **numpy + scipy + the standard library**. PyYAML is an
optional extra (`pip install -e .[yaml]`); without it, JSON model definitions
work unchanged.

## Input schema: model definition

```jsonc
{
  "name": "generic-adult-pbpk",
  "description": "...",                      // reproduced in every report
  "physiology": {
    "body_weight_kg": 70.0,
    "renal_function": 1.0                    // relative to the reference subject
  },
  "drug": {
    "name": "model compound A",
    "fraction_unbound": 0.1,                 // fu, drives organ clearance
    "absorption_rate_constant_per_h": 1.2,   // ka
    "fraction_absorbed": 0.9,                // Fa
    "molecular_weight": 350.0
  },
  "central": {
    "name": "plasma",
    "volume_l": 3.0,
    "systemic_clearance_l_per_h": 0.0        // lumped clearance, if any
  },
  "absorption": { "name": "gut_lumen" },
  "compartments": [
    {
      "name": "liver",
      "volume_l": 1.8,
      "blood_flow_l_per_h": 24.0,
      "partition_coefficient": 3.0,          // Kp
      "intrinsic_clearance_l_per_h": 600.0,  // CLint, acts on fu * C / Kp
      "renal_clearance_l_per_h": 0.0,
      "inflow_from": "plasma",
      "outflow_to": "plasma",                // "liver" creates a portal path
      "receives_absorption": false           // at most one compartment may set this
    }
  ],
  "pd": {
    "baseline_effect": 0.0,
    "maximum_effect": 100.0,
    "ec50_mg_per_l": 0.8,
    "hill_coefficient": 1.6,
    "effect_compartment_ke0_per_h": 0.25,
    "target_kd_mg_per_l": 0.5,
    "engagement_threshold": 0.5
  }
}
```

The bundled definition is
`src/pbpk_orchestrator/config/default_model.json`.

## Output schema

`--format json` writes `{"disclaimer", "model", "analyses", "population",
"sensitivity"}`. One analysis looks like this (values captured from the
oral q12h run):

```jsonc
{
  "label": "Oral 100 mg q12h x 10",
  "n_doses": 10,
  "interval_h": 12.0,
  "total_dose_mg": 1000.0,
  "bioavailability_assumed": 0.525,
  "mass_balance_error_mg": 1.1e-13,
  "nca": {
    "cmax_mg_per_l": 0.5595457676018677,
    "tmax_h": 108.26666666666667,
    "auc_last_mg_h_per_l": 11.626879138198355,
    "auc_inf_mg_h_per_l": 11.626879189335563,
    "lambda_z_per_h": 0.276573132379771,
    "half_life_h": 2.5061985399513205,
    "r_squared": 1.0,
    "clearance_l_per_h": 45.1549791251599,
    "volume_of_distribution_l": 163.26596418323172,
    "accumulation_ratio": 1.025288122492171,
    "accumulation_ratio_closed_form": 1.0375525900345866,
    "cmin_ss_mg_per_l": 0.008241662180297418,
    "cavg_ss_mg_per_l": 0.0968885399741508,
    "auc_tau_ss_mg_h_per_l": 1.1626624796898095
  },
  "pd": { "peak_direct_effect": 0.0, "effect_site_delay_h": 0.0, "...": 0.0 },
  "target_engagement": { "peak_occupancy": 0.0, "time_above_threshold_h": 0.0 }
}
```

Concentration units are mg/L, amounts mg, times hours, volumes litres, flows
and clearances L/h.

## Demo output

Captured from `python main.py --subjects 60` on Python 3.13, numpy 2.5,
scipy 1.18 (abridged):

```text
==============================================================================
MODEL: generic-adult-pbpk
==============================================================================
  Illustrative six-compartment adult PBPK model for a hypothetical small-
  molecule compound. All parameter values are generic teaching values chosen
  by the author; they are not measurements of any real drug or any real
  subject.

  compound            : model compound A
  body weight         : 70.0 kg
  renal function      : 1.00 (relative to reference)
  fraction unbound    : 0.100
  ka / Fa             : 1.20 1/h / 0.90

  compartment       V (L)   Q (L/h)     Kp  CLint (L/h)  drains to
------------------------------------------------------------------------------
  plasma             3.00         -      -         0.00  -
  gut_wall           0.65     60.00   1.50         0.00  liver
  liver              1.80     24.00   3.00       600.00  plasma
  kidney             0.31     66.00   2.00       120.00  plasma
  peripheral        32.00     45.00   2.50         0.00  plasma

  well-stirred hepatic extraction ratio : 0.417
  predicted oral bioavailability F      : 0.525

==============================================================================
REGIMEN: IV bolus 100 mg
==============================================================================
  total dose administered : 100 mg (1 dose(s))
  mass balance error      : 1.14e-13 mg

  Pharmacokinetics
------------------------------------------------------------------------------
    Cmax                     33.3333 mg/L
    AUC(0-inf)                2.2205 mg*h/L
    terminal half-life         2.506 h (lambda_z r^2 = 1.0000)
    clearance                 45.034 L/h
    volume of distribution    162.83 L

  Pharmacodynamics (sigmoid Emax, effect compartment)
------------------------------------------------------------------------------
    peak direct effect         99.74
    peak effect-site effect    15.36
    time of peak effect        0.583 h
    effect-site delay          0.583 h
    hysteresis loop area    126.7468

==============================================================================
REGIMEN COMPARISON
==============================================================================
regimen                             Cmax    Tmax      AUCinf    t1/2       CL
------------------------------------------------------------------------------
IV bolus 100 mg                  33.3333    0.00      2.2205    2.51    45.03
IV infusion 100 mg / 2 h          0.7778    2.00      2.2147    2.51    45.15
Oral 100 mg single                0.5509    0.26      1.1627    2.51    45.15
Oral 100 mg q12h x 10             0.5595  108.27     11.6269    2.51    45.15

==============================================================================
POPULATION SIMULATION (Monte-Carlo, log-normal between-subject variability)
==============================================================================
  subjects: 60   seed: 20260101
  body weight  P50 = 72.1 kg (range 42.4-105.0)
  renal function P50 = 1.00 (range 0.68-1.50)

  metric                              P5         P50         P95
------------------------------------------------------------------------------
  Cmax (mg/L)                     0.3354      0.5782      0.8949
  AUC(0-inf) (mg*h/L)             8.1381     11.5456     18.2834
  half-life (h)                   1.8503      2.4913      3.4905
  clearance (L/h)                28.7191     45.4796     64.5160

==============================================================================
LOCAL SENSITIVITY (one-at-a-time, normalised elasticities)
==============================================================================
  metric: auc_inf_mg_h_per_l   nominal value: 2.2207

  parameter                              dY/Y per dP/P  interpretation
------------------------------------------------------------------------------
  fraction_unbound                             -0.6415  moderate
  liver.intrinsic_clearance                    -0.4514  moderate
  kidney.renal_clearance                       -0.1900  weak
  central_volume                               -0.0003  negligible
  peripheral.volume                            -0.0000  negligible
  peripheral.partition_coefficient             -0.0000  negligible
  absorption_rate_constant                      0.0000  negligible
```

### Reading the numbers

The simulated clearance of 45.15 L/h is not a fitted value: the well-stirred
model predicts a hepatic clearance of `Q_h * fu * CLint / (Q_h + fu * CLint)`
with `Q_h = 84` L/h (arterial 24 plus portal 60), which gives 35.0 L/h, plus a
renal clearance of 10.15 L/h, for 45.15 L/h in total. Likewise the simulated
oral AUC ratio of 0.5239 reproduces `Fa * (1 - E_h) = 0.9 * 0.583 = 0.525`.
The sensitivity coefficients are self-consistent in the same way: the
elasticity of the unbound fraction (-0.64) is the sum of the two organ
clearance elasticities (-0.45 and -0.19), because `fu` scales both.

The simulated accumulation ratio (1.025) is slightly below the superposition
closed form (1.038) because the oral profile is not mono-exponential over a
dosing interval; the closed form uses `lambda_z` alone. Both numbers are
reported so the gap is visible rather than hidden.

## Verification

Correctness is asserted against closed-form solutions rather than against
stored output:

| Check | Expected | Implemented in |
| --- | --- | --- |
| IV bolus, one compartment | `C(t) = D/V * exp(-ke t)` | `tests/test_pbpk.py` |
| IV infusion | `C(t) = R0/CL * (1 - exp(-ke t))`, `Css = R0/CL` | `tests/test_pbpk.py` |
| Oral single dose | Bateman function and `Tmax = ln(ka/ke)/(ka-ke)` | `tests/test_pbpk.py` |
| Linearity | AUC proportional to dose; superposition of repeated doses | `tests/test_pbpk.py` |
| Mass balance | depot + tissues + eliminated equals dose, error < 1e-6 mg | `tests/test_pbpk.py` |
| Steady-state clearance | sum of well-stirred organ clearances | `tests/test_pbpk.py` |
| Oral bioavailability | `F = Fa * (1 - E_h)` | `tests/test_pbpk.py` |
| Accumulation | `R = 1 / (1 - exp(-lambda_z * tau))` | `tests/test_nca.py` |
| Effect compartment | convolution solution for exponential input | `tests/test_pd.py` |
| Sensitivity | `d(ln AUC)/d(ln CL) = -1` for linear kinetics | `tests/test_population_sensitivity.py` |

```text
$ python -m pytest -q
55 passed
```

A note on numerical method: a PBPK plasma compartment equilibrates with the
tissues within minutes, so a uniform output grid badly over-estimates the
trapezoidal AUC immediately after a bolus. The solver therefore splits the
integration at every input discontinuity and adds log-spaced output samples
after each one, which brings the AUC error down from roughly 15 % to 0.2 %.

## Methods and citations

Only openly published, standard equations are implemented. They are named here
rather than quoted; consult the sources for their derivation.

| Component | Method | Source |
| --- | --- | --- |
| Perfusion-limited tissue distribution | Flow-limited compartment with partition coefficient `Kp` | Rowland, Benet and Graham, *J. Pharmacokinet. Biopharm.* 1 (1973) 123-136 |
| Hepatic extraction and first pass | Well-stirred model, `E_h = fu*CLint/(Q + fu*CLint)` | Wilkinson and Shand, *Clin. Pharmacol. Ther.* 18 (1975) 377-390 |
| NCA, superposition, accumulation | Trapezoidal AUC, terminal `lambda_z`, `R = 1/(1-exp(-lambda_z*tau))` | Gibaldi and Perrier, *Pharmacokinetics*, 2nd ed. (1982) |
| Concentration-effect relationship | Sigmoid (Hill) Emax model | Hill, *J. Physiol.* 40 (1910) iv-vii; Holford and Sheiner, *Clin. Pharmacokinet.* 6 (1981) 429-453 |
| Hysteresis | Effect compartment, `dCe/dt = ke0 (Cp - Ce)` | Sheiner, Stanski, Vozeh, Miller and Ham, *Clin. Pharmacol. Ther.* 25 (1979) 358-371 |
| Between-subject variability | Log-normal random effects, `P_i = P_pop * exp(eta_i)` | Sheiner and Beal, *J. Pharmacokinet. Biopharm.* 8 (1980) 553-571 |
| Allometric covariate scaling | Volumes with exponent 1, flows and clearances with exponent 0.75 | West, Brown and Enquist, *Science* 276 (1997) 122-126 |
| Local sensitivity | Normalised one-at-a-time elasticities by central difference | Saltelli, Ratto, Andres et al., *Global Sensitivity Analysis: The Primer* (2008) |
| Numerical integration | LSODA, `rtol = 1e-9`, `atol = 1e-12` | `scipy.integrate.solve_ivp` |

## Disclaimer

**Research and educational use only.** Every parameter in this repository is a
generic, simulated value chosen by the author for teaching purposes. They are
not measurements of any real drug, product, formulation or subject, and no
part of this software has been validated against experimental data. This
software must not be used for clinical, diagnostic or regulatory purposes, and
must not be used to guide the treatment of any person. Dosing decisions
require a qualified clinician.

## Author

**Naresh Vallakati** - computational pharmacologist.

MS in Pharmacology and Toxicology, Wright State University, Dayton, Ohio
(2025-present); B.Pharm, JNTU Hyderabad. Interests: physiologically based
pharmacokinetics, exposure-response modelling and quantitative approaches to
early safety assessment.

GitHub: [nareshbhargava98](https://github.com/nareshbhargava98) -
nareshbhargava98@gmail.com

## License

MIT. See [LICENSE](LICENSE).


<!-- agent-showcase -->
## Synthetic agent showcase

See [SHOWCASE.md](SHOWCASE.md) for the source-linked report, animated walkthrough, and [SKILLS.md](SKILLS.md) index. The example is synthetic and not validated for clinical or regulatory use.
