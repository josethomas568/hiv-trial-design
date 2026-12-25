# Design and monitoring of a four-arm HIV trial

**First complete draft, December 24, 2026 (started the same day).** A portfolio exercise with the question, arms and public data of ACTG 175 (2,139 patients). It is not the real protocol, and the author did not work on the trial. Version 1.0 of `docs/SAP.md` was committed before the patient data was downloaded.

## Result
All three other regimens had less disease progression than zidovudine alone. This **reproduces a published result**; it is not a discovery.

| Against zidovudine | Hazard ratio (95% interval) | Log-rank p, Holm | Limit first crossed |
|---|---|---|---|
| Zidovudine + didanosine | 0.49 (0.39 to 0.63) | < 0.0001 | Look 1 (143 events) |
| Zidovudine + zalcitabine | 0.52 (0.41 to 0.66) | < 0.0001 | Look 2 (277 events) |
| Didanosine | 0.59 (0.47 to 0.74) | < 0.0001 | Look 2 (277 events) |

![Progression by arm](output/progression.png)
![Monitoring limits](output/monitoring.png)

Read the board reports: [look 1](docs/MONITORING_REPORT_look1.md), [look 2](docs/MONITORING_REPORT_look2.md).

**The effect was not constant.** The proportional-hazards test failed for the two combinations (p = 0.020 and 0.009). One hazard ratio is thus an average over time. A later check, *not planned*, shows a larger effect in the first year (0.35 to 0.44) than after it (0.54 to 0.65). Over 1,000 days, patients had on average 75 to 93 more days without progression.

## Design
- Three comparisons against zidovudine, hazard ratio 0.65, 80% power each, 5% family-wise error.
- 228 events for each comparison, 560 patients per arm, 2,240 in total.
- Three looks at 138, 276 and 413 pooled events; the last look also waits for month 36. Limits for |Z|: 4.422, 3.028, 2.412.

## Checks by simulation (10,000 simulated trials for each scenario)
These numbers describe the design. They are not patient results.

| Check | Pass mark | Result | Pass? |
|---|---|---|---|
| Power for each comparison | 78% to 82% | 80.1%, 80.4%, 80.0% | Yes |
| Family-wise error | 5.4% or less | 4.85% | Yes |
| Limits against `rpact` | less than 0.01 | less than 0.01 | Yes, after a correction (below) |
| Randomization imbalance | 2 or less | 2 | Yes |
| Hazard ratios, R against Python | less than 0.001 | less than 0.00000001 | Yes |

**Corrections, December 24, 2026.** (1) The first version applied the spending function to both sides together. The standard method applies it to each side. The `rpact` test failed and showed the error. (2) The first run on patient data used all 521 events at look 3. The plan says 413. The code now follows the plan; all three comparisons cross the limit in both versions.

**Improvement, plan version 1.1 (December 24, 2026).** In version 1.0, the pooled event count alone set the final look. If only one drug works, that look comes too early and power for the drug is 70%. The final look now also waits for month 36, and power is 80%. We adopted this after the patient data was analyzed, but it does not use that data, and the replay on patient data does not change. Version 1.0 results: power 79.4%, 79.7% and 79.4%; family-wise error 4.3%.

**Remaining weak point (not planned).** If the drugs start to work only after one year, power falls to 52%. If the effect fades after one year, power is 76%.

## Limits
- We knew the published result and the size of the public file before we wrote the plan.
- The public data has no enrollment dates and no adverse events. We cannot rebuild calendar looks or report safety.
- Each patient in the public file has a week-20 CD4 count, and the published trial had more patients (2,467). Patients without the count were probably left out, which can bias the comparison.
- At look *k* all patients are counted from entry, as if they entered on one day. Real looks would be different.
- Bonferroni is safe but not the most powerful method.

## Run
R 4.3 with `survival`, `testthat`, `rpact`, `mvtnorm`, `ggplot2`; Python 3 with `numpy`, `pandas`.
```
Rscript tests/test_design.R
Rscript tests/test_analyze.R
Rscript run_design.R
Rscript run_final_look_rule.R
Rscript run_changing_effect.R
Rscript run_analysis.R data/ACTG175.txt
```

Data: file `data/ACTG175.txt.gz` in the CRAN package `speff2trial` 1.0.4 (GPL-2). Unzip it to `data/ACTG175.txt`. It is not in this repository.

Reference: Hammer SM et al. N Engl J Med 1996;335:1081-1090.
