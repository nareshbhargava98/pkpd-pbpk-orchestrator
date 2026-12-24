# Skill index

The existing [AGENTS.md](AGENTS.md) defines the operating contract. These
playbooks are documentation for a human or compatible assistant; their
presence does not mean an autonomous runtime is running.

- [Design Dosing Regimen](skills/design-dosing-regimen.md)
- [Evidence Handoff Review](skills/evidence-handoff-review.md)
- [Extend Pbpk Model](skills/extend-pbpk-model.md)
- [Interpret Sensitivity Analysis](skills/interpret-sensitivity-analysis.md)
- [Link Pk To Pd](skills/link-pk-to-pd.md)
- [Run Population Simulation](skills/run-population-simulation.md)

The evidence-handoff example is a deterministic, offline metadata check.
Bundled examples are synthetic and not validated for clinical or regulatory use.

<!-- review-case -->
## Pharmacometrics example

[Which model produced the curve?](skills/review-model-definition/SKILL.md) · [Metadata exercise](examples/evidence_case.json) · [Expected JSON](examples/expected-handoff.json)

Request the model specification that belongs to this report before interpreting differences between curves.

<!-- report-review -->
## Report review

[Does the simulation balance?](SHOWCASE.md) · [Skill](skills/check-report/SKILL.md) · [Offline reviewer](agents/report.py)

A numerical check cannot establish predictive accuracy or guide dosing.
