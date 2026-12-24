---
name: check-report
description: Reconcile the aggregate figures in the pharmacometrics example and verify a proposed JSON summary.
---

# Does the simulation balance?

1. Use `examples/report-input.json` only. The figures are a snapshot from README.md · Demo output and mass balance test specification.
2. Compare the recorded mass balance error with the repository’s numerical tolerance. Keep the units and source references together.
3. Run `python -m agents.report` and compare with `examples/report-result.json`.
4. To evaluate a model answer, pass its raw JSON to `python -m agents.report check` on standard input.
   Reject mismatched values, missing sources and changed review status.
5. Explain this limit: A numerical check cannot establish predictive accuracy or guide dosing. Leave approval to a human.
