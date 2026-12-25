# Design and monitoring of a four-arm HIV trial

**Status: draft, started December 24, 2026. Design part done. The patient data is not analyzed yet.**

A portfolio exercise with the question and arms of ACTG 175. It is not the real protocol. Read `docs/PROTOCOL_SYNOPSIS.md` and `docs/SAP.md` first; both were committed before any patient data was downloaded.

## Design
- Three comparisons against zidovudine, hazard ratio 0.65, 80% power each, 5% family-wise error.
- 228 events for each comparison, 560 patients per arm, 2,240 in total.
- Three looks at 138, 276 and 413 pooled events. Limits for |Z|: 4.422, 3.028, 2.412.

## Checks by simulation (10,000 simulated trials for each scenario)
These numbers describe the design. They are not patient results.

| Check | Pass mark | Result | Pass? |
|---|---|---|---|
| Power for each comparison | 78% to 82% | 79.4%, 79.7%, 79.4% | Yes |
| Family-wise error | 5.4% or less | 4.3% | Yes |
| Limits against `rpact` | less than 0.01 | less than 0.01 | Yes, after a correction (below) |
| Randomization imbalance | 2 or less | 2 | Yes |
| Hazard ratios, R against Python | less than 0.001 | Tested on simulated data only | Not yet |

**Correction, December 24, 2026.** The first version applied the spending function to both sides together. The standard method applies it to each side. The `rpact` test failed and showed the error.

**Weak point.** If only one drug works, the pooled event count fills early and power falls to 70%. A rule that also waits until month 36 for the final look brings it back to 79%, with a family-wise error of 4.9% when no drug works. This was *not planned*; the plan has not changed.

## Limits
- We knew the published result and the size of the public file before we wrote the plan.
- The public data has no enrollment dates and no adverse events. We cannot rebuild calendar looks or report safety.
- The simulations assume proportional hazards and constant event rates.

## Run
R 4.3 with `survival`, `testthat`, `rpact`, `mvtnorm`; Python 3 with `numpy`, `pandas`.
```
Rscript tests/test_design.R
Rscript tests/test_analyze.R
Rscript run_design.R
Rscript run_final_look_rule.R
```
