---
name: interpret-sensitivity-analysis
description: Run and interpret one-at-a-time local sensitivity coefficients to decide which parameters need better measurement.
---

# Interpret a sensitivity analysis

A local, one-at-a-time analysis perturbs one parameter at a time around the
nominal model and reports the normalised elasticity

```
S = (dY / Y) / (dP / P)
```

estimated by a central difference. An elasticity of `-1` means a one per cent
increase in the parameter lowers the metric by one per cent.

## Steps

1. Choose the metric. `auc_inf_mg_h_per_l` answers "what controls total
   exposure"; `cmax_mg_per_l` answers "what controls the peak".
2. Choose the step. Values between 0.01 and 0.05 balance truncation error
   against solver noise. Repeat the analysis at two step sizes; coefficients
   that move materially are not reliable.
3. Rank the coefficients by absolute magnitude.
4. Sanity-check the structure. Parameters that act through the same mechanism
   should decompose additively; for example the unbound fraction elasticity
   should approximately equal the sum of the elasticities of the organ
   clearances it scales.

## How to read the result

* `|S| >= 0.75` strong: this parameter dominates the metric.
* `0.25 <= |S| < 0.75` moderate.
* `0.05 <= |S| < 0.25` weak.
* `|S| < 0.05` negligible: refining this measurement will not change the
  conclusion.

## Output contract

A ranked table (parameter, elasticity, interpretation), the two or three
parameters worth measuring better, and an explicit statement that the
analysis is local: it describes the neighbourhood of the nominal parameter
set only and does not capture interactions. Recommend a global method if the
question concerns a wide parameter range.

## Stop conditions

* Stop if the nominal metric is zero; the normalisation is undefined.
* Stop if a perturbed simulation fails to integrate, and report which
  parameter caused it.
