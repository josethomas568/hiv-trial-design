# Statistical analysis plan

Version 1.1, December 24, 2026. Version 1.0 was written before the patient data was downloaded. Version 1.1 adds one change (section 9), made **after** the patient data was analyzed.

## 1. What was already known
- ACTG 175 is published. We knew that the three other regimens did better than zidovudine alone. The final analysis is thus a **reproduction, not a new discovery**.
- We knew that the public file has 2,139 patients. The target effect (0.65) was chosen so that the design has about this size. In a real trial, clinicians choose the target effect.
- Before this plan was final, we did sample-size arithmetic for hazard ratios 0.60, 0.65 and 0.70. No patient data was used.

## 2. Question
Does the design keep its error rate and its power, and what does a monitoring board see at each look?

## 3. Data
- `ACTG175`, 2,139 patients, from the R package `speff2trial` 1.0.4 (GPL-2 on CRAN). The data is not put in this repository.
- Fields used: `arms`, `strat`, `days`, `cens`, `cd40`, `cd420`, `cd80`, `age`, `wtkg`, `karnof`, `gender`, `race`, `symptom`, `offtrt`.
- Checks: 2,139 unique patients, four arms, no missing value in the fields used, `days` more than zero. Stop on a failure.
- The file has **no enrollment dates and no adverse events**.

## 4. Sample size
Schoenfeld event formula. Patients from the exponential accrual model. Increase for the interim looks. Check by simulation.

## 5. Randomization
Stratified permuted blocks of 4 and 8 in random order, fixed seed. It is a demonstration, not the schedule of the real trial.

## 6. Monitoring
- Limits: Lan-DeMets spending, O'Brien-Fleming type, two-sided 1.67% for each comparison. Information = pooled events / planned pooled events.
- **Replay on real data.** There are no enrollment dates, so calendar looks cannot be rebuilt. Look *k* censors all patients at the follow-up day on which the pooled event count first reaches the planned number. This is the same as a trial that enrolls all patients on one day. If the data has fewer events than planned, the final look uses all the data and the report says so.
- If a limit is crossed, the report states it. The replay continues, so that the reader sees all looks.

## 7. Final analysis
- Primary: log-rank test, stratified by previous therapy, each active arm against control, against the final monitoring limit.
- Estimate: Cox model, stratified, hazard ratio and 95% interval. Kaplan-Meier curves with numbers at risk.
- Supporting: Holm adjustment without interim looks; unstratified log-rank; proportional-hazards test (Schoenfeld residuals).
- All patients stay in the arm to which they were assigned.
- No subgroup analysis. A later one is marked "not planned".

## 8. Pass marks
| # | Check | Pass mark |
|---|---|---|
| 1 | Simulated power for each comparison, hazard ratio 0.65 | 78% to 82% |
| 2 | Simulated family-wise error, no true effect | 5.4% or less (5% plus simulation error) |
| 3 | Our limits against the `rpact` package | Differ by less than 0.01 |
| 4 | Randomization | Arms differ by 2 or less in each stratum; same seed gives same list |
| 5 | Hazard ratios computed again with separate Python code | Differ by less than 0.001 |

Simulations: 10,000 trials for each scenario, fixed seed. A failed mark is reported as failed. Marks do not change after the result is seen.

## 9. Changes to this plan
**Change 1, December 24, 2026 (version 1.1).** The final look waits for the planned pooled events **and** for month 36 after the first enrollment.
- Reason: if only one drug works, the pooled count fills early and power for that drug falls to 70%. The simulation showed this before the patient data was downloaded.
- The change was adopted after the patient data was analyzed. It does not use that data and does not change the limits.
- The replay on patient data does not change: the file has no enrollment dates, so month 36 cannot be found.
- Pass marks 1 and 2 stay the same and are checked again with the new rule. The version 1.0 results stay in `output/operating_characteristics_v1.0.csv`.
