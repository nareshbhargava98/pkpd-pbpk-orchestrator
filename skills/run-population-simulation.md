---
name: run-population-simulation
description: Run a Monte-Carlo population simulation with covariate effects and report percentile exposure bands.
---

# Run a population simulation

Use this workflow when the question is about variability between subjects
rather than a single typical profile.

## Configure the run

1. Choose the random effects. `PopulationSpec.variability` maps a parameter
   name to the standard deviation of its log-normal random effect
   (`P_i = P_pop * exp(eta_i)`), which is approximately the coefficient of
   variation for small values.
2. Choose the covariate distribution. `CovariateDistribution` samples body
   weight and relative renal function and truncates both to physiologically
   plausible bounds.
3. Fix the seed. Every reported number must be reproducible from the seed in
   the report header.
4. Choose the number of subjects. Start at 200; increase only if the
   percentile bands are visibly unstable between two seeds.

## Checks before you report

* Re-run with a second seed and confirm the P50 moves by less than the
  precision you intend to quote.
* Confirm the geometric mean of a varied parameter returns the typical value;
  a drift means the random effects were applied on the wrong scale.
* Confirm the percentile bands are ordered and bracket the individual
  profiles.

## Output contract

Report, in this order:

1. Number of subjects, seed and the variability model used.
2. Covariate summary (median and range).
3. A percentile table for Cmax, AUC, half-life and clearance.
4. Concentration-time bands at a readable number of time points.
5. The fraction of subjects outside any stated exposure window, with the
   covariate pattern that explains them.

## Stop conditions

* Stop if any simulated subject produces a non-finite concentration.
* Do not present percentile bands as a prediction for a named individual.
* Refuse any request to use the output for individual dose selection.
