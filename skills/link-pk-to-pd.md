---
name: link-pk-to-pd
description: Connect a simulated concentration-time profile to effect and target engagement, and diagnose hysteresis.
---

# Link PK to PD

## Choose the model before you fit anything

1. Plot effect against plasma concentration for the simulated profile.
   * A single-valued curve means a direct-effect model is adequate.
   * A loop means the effect lags the plasma concentration; use the effect
     compartment.
2. For a direct effect use the sigmoid Emax model
   `E = E0 + Emax * C^h / (EC50^h + C^h)`. The Hill coefficient `h` changes
   the steepness, not the position of the half-maximal point.
3. For a delayed effect add the effect compartment
   `dCe/dt = ke0 * (Cp - Ce)` and drive the Emax model with `Ce`. Larger
   `ke0` collapses the loop onto the direct-effect curve.

## Quantities to report

* Peak direct effect and peak effect-site effect.
* Time of the effect-site peak and the lag behind the plasma peak.
* Signed hysteresis loop area; a positive value is the counter-clockwise loop
  expected from an effect-site delay.
* Equilibrium target engagement `C / (C + Kd)`: peak occupancy, average
  occupancy and time above the occupancy threshold.

## Diagnostics

* A negative apparent lag means the peak search crossed a dosing interval;
  restrict the comparison to a single interval at steady state.
* An effect that saturates at every dose means the regimen sits far above
  EC50; reduce the dose before concluding anything about the exposure-response
  relationship.
* Occupancy and effect disagree when the Hill coefficient is not one; say so
  rather than treating them as interchangeable.

## Output contract

Report the PD model chosen, why, the parameter values, the quantities above,
and the exposure range over which the conclusion holds. State that the PD
parameters are illustrative and that no efficacy or safety claim follows.

## Stop conditions

* Refuse to infer a clinical dose, a therapeutic window or a safety margin.
* Stop if the PD parameters are not supplied; do not invent EC50 values.
