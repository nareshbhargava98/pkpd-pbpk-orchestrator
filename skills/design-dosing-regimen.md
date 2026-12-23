---
name: design-dosing-regimen
description: Explore IV and oral dosing regimens for a PBPK model and recommend a candidate schedule against exposure targets.
---

# Design a dosing regimen

Use this workflow to turn an exposure target into a candidate regimen for a
simulated compound.

## Inputs you must collect first

| Input | Example | Notes |
| --- | --- | --- |
| Model definition | `src/pbpk_orchestrator/config/default_model.json` | JSON (or YAML with the optional extra). |
| Target metric | `Cavg,ss >= 0.1 mg/L` | Must be one of the NCA fields. |
| Constraints | `Cmax <= 1 mg/L`, oral only, q12h | Written down before simulating. |
| Horizon | `>= 7 half-lives` or `>= 5 intervals` | Needed for steady state. |

## Steps

1. Load the model and report the derived constants: hepatic extraction ratio,
   predicted oral bioavailability, and the compartment table.
2. Simulate a single IV bolus to obtain `CL`, `Vz` and terminal half-life.
   These anchor every later calculation.
3. Compute the first-pass estimate of the maintenance dose from
   `Dose = CL * Cavg,target * tau / F`, then simulate it.
4. Compare at least three candidate intervals (for example q8h, q12h, q24h)
   with `PKPDOrchestrator.compare`. Report Cmax, Cmin, Cavg and the
   accumulation ratio next to the superposition closed form.
5. Confirm linearity with `dose_proportionality` before extrapolating to a
   dose you have not simulated.
6. Check the PD layer: peak effect, effect-site delay and time above the
   target engagement threshold.

## Output contract

Report a table of candidate regimens, the recommended one, the quantitative
reason it was chosen, and the assumptions that would invalidate it. State
explicitly that the result is a simulation of a hypothetical compound and is
not a dosing recommendation for any person.

## Stop conditions

* Stop and report if the mass balance error exceeds `1e-6` mg.
* Stop if no simulated regimen meets the target; report the gap instead of
  extrapolating beyond the simulated dose range.
* Refuse to translate the output into clinical advice.
