---
name: extend-pbpk-model
description: Add or modify a compartment in the model definition and verify that the extended model is still mass conserving and physiologically consistent.
---

# Extend the PBPK model

Compartments are data. Adding a tissue is an edit to the model definition
file, never a code change.

## Compartment schema

```json
{
  "name": "muscle",
  "volume_l": 29.0,
  "blood_flow_l_per_h": 45.0,
  "partition_coefficient": 2.5,
  "intrinsic_clearance_l_per_h": 0.0,
  "renal_clearance_l_per_h": 0.0,
  "inflow_from": "plasma",
  "outflow_to": "plasma",
  "receives_absorption": false
}
```

* `inflow_from` and `outflow_to` must name the central compartment or another
  declared compartment. A tissue that drains into the liver creates a portal
  path and therefore first-pass metabolism.
* `receives_absorption` marks the compartment that absorbed oral drug enters.
  At most one compartment may set it.
* Elimination acts on the unbound emergent concentration `C / Kp`.

## Verification checklist

Run every item before reporting an extended model.

1. `python -m pytest -q` is green.
2. Mass balance error stays below `1e-6` mg for IV bolus, infusion and oral
   multiple dosing.
3. Steady-state clearance from a long infusion equals the sum of the
   well-stirred organ clearances computed by hand.
4. A non-eliminating tissue equilibrates to `Kp` times the plasma
   concentration at steady state.
5. Simulated oral bioavailability matches `Fa * (1 - E_h)` within one per
   cent when a hepatic first-pass path exists.
6. Total blood flow through the compartments does not exceed the cardiac
   output you intend to represent.

## Output contract

Report the compartment added, the verification numbers above, and the change
each metric showed relative to the previous model. Label every parameter
value as illustrative unless you can cite its source.

## Stop conditions

* Stop if the model definition fails validation; report the exact message.
* Stop if mass balance degrades; a topology error is more likely than a
  solver problem.
