# Pharmacometrics: Does the simulation balance?

Compare the recorded mass balance error with the repository’s numerical tolerance.

**Source:** README.md · Demo output and mass balance test specification in `pkpd-pbpk-orchestrator`. The download includes the aggregate snapshot,
not the underlying dataset. These are synthetic project examples or software checks.

| Measure | Value |
| --- | ---: |
| Tolerance (mg) | 1e-06 |
| Absolute error (mg) | 1.14e-13 |

**Calculation:** 1.14e-13 mg compared with a limit of 1e-06 mg

The reported discrepancy falls below the numerical tolerance. This checks the accounting in one simulation. **Limit:** A numerical check cannot establish predictive accuracy or guide dosing.

## Reproduce the calculation

From the extracted folder or repository root, use Python 3.11 or later. No dependencies or API keys are needed.

```console
python -m agents.report
python -m agents.report prompt
```

The first command calculates the [result](examples/report-result.json) from the
[source snapshot](examples/report-input.json). It does not rerun the underlying study.
The second prints the [model prompt](examples/report-prompt.txt) locally.

## Check a Claude or ChatGPT answer

Optionally paste only the supplied prompt into a new chat. Save the JSON reply without
Markdown fences as `reply.json`. Use `Get-Content -Raw reply.json | python -m agents.report check`
in PowerShell or `python -m agents.report check < reply.json` in a POSIX shell.
Try removing a source in a copy: the checker should reject it. No data is sent automatically.
Agreement checks arithmetic and provenance, not scientific validity.

[Review skill](skills/check-report/SKILL.md) · Research and education only. Human review required.
