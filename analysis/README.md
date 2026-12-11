# Analysis code

Every table and figure in the study is rebuilt by the scripts in this folder. A survey-weighted logistic
regression sets each adult's expected risk of hypertension from age, sex, race/ethnicity and BMI, with an
Explainable Boosting Machine (EBM) and XGBoost as comparison models; positive deviants (normotensive adults
in the top 20% of predicted risk) are then compared with high-risk hypertensive adults on diet and lifestyle.
The models are developed on NHANES 2017–2018 and validated unchanged on NHANES August 2021–August 2023,
where the positive-deviance analysis is repeated.

## Running it

```bash
bash ../data/download_nhanes.sh     # once: the 18 NHANES files
pip install -r ../requirements.txt  # Python packages
bash run_all.sh                     # from this folder; R 4.x must be on the PATH
```

`run_all.sh` runs every script in order (about 5 minutes on an Apple-silicon Mac), writes the log to
`output/run_all.log` and the package versions to `output/software_versions.txt`. Set `PYTHON` to choose
the interpreter (`PYTHON=../.venv/bin/python bash run_all.sh`).

| Step | Script | What it does |
|---|---|---|
| 1 | `01_build_analytic.py` | Reads the 18 NHANES files, derives every variable, applies the 8 exclusion steps in each cycle |
| 2 | `02_stage1_logistic.R` | Main expected-risk model: survey-weighted logistic regression (R `survey`), restricted cubic splines for age and BMI, applied unchanged to 2021–2023 |
| 3 | `03_stage1_models.py` | EBM and XGBoost; AUROC, Brier score and calibration for all three models; optimism-corrected bootstrap (200 refits), 10-fold cross-validation check, design-based 95% CIs; top 20%; agreement between models; Stage 1 figures |
| 4 | `04_checkpoint1.R` | Checkpoint 1: sample sizes, positive deviants and comparison participants, overall and by income; design-based calibration |
| 5 | `05_checkpoint2_diet_descriptives.R` | Checkpoint 2: survey-weighted table of every dietary and lifestyle variable, both cycles |
| 6 | `06_stage2_positive_deviance.R` | Stage 2: single-exposure, mutually adjusted and DASH models, all adjusted for total energy; exploratory nutrients (sodium, potassium, magnesium, calcium per 1,000 kcal); income stratification and interaction tests; all sensitivity analyses; replication; dietary benchmarks. Run a second time with `--no-energy` (writes `output/stage2_without_energy/`) for the before/after comparison |
| 7 | `07_stage2_figures.py` | Forest plots and dietary-benchmark figure |
| 8 | `08_paper_tables.R` | Publication tables (Tables 1–7, S1–S5, S7) as formatted CSV |
| 9 | `09_paper_figures.py` | Study-design and participant-flow figures; all figures numbered at 300 dpi, written to `../figures` |
| 10 | `10_export_word.py` | `../reports/Results_Tables_and_Figures.docx` with every table and figure, captioned |
| 11 | `11_feedback_checks.R` | Checks requested in the study nutritionist's review: hypertension prevalence, observed vs predicted risk in the top 20%, missing income, energy adjustment before/after, the figures behind the dietary-benchmark interpretation (`output/feedback_checks/`) |
| 12 | `12_model_checks.py` | Further checks of the reference model reported in the journal manuscript (`output/model_checks/`): sample size (Riley et al. 2020); paired AUROC differences, EBM and XGBoost minus the logistic model, in 2021–2023; decision-curve analysis; what the predicted probability means for untreated adults never told of high blood pressure, with a model fitted in that group; the main model on the step-7 samples; how well each model separates positive deviants within the high-risk group (AUROC<sub>PD</sub>); expected vs observed share of normotensive adults in the top 25%, 20% and 10% |

`06_stage2_positive_deviance.R --selftest` reruns every Stage 2 code path on randomly permuted
positive-deviant labels (results meaningless by design, written to `output/selftest/`), as a check
of the code that does not depend on the findings.

## Requirements

- Python 3.10 or later with pandas, numpy, scipy, scikit-learn, xgboost, interpret, pyreadstat,
  matplotlib and python-docx (`../requirements.txt`)
- R 4.x with the `survey` package
- Exact versions used for the reported results: `output/software_versions.txt`. Random seeds are fixed (2026).

## Coding decisions not fixed by the methodology

1. **Medication (2017–2018).** Adults told they had high blood pressure but never told to take medicine
   (BPQ040A = 2) are coded as not taking medication.
2. **Alcohol.** ALQ121 frequencies are converted to drinking days per week at category midpoints
   (e.g. "2–3 times a month" = 2.5 × 12/52) and multiplied by ALQ130 (15 = "15 or more"). Adults who never
   drank or did not drink in the past year are non-drinkers, the reference category.
3. **Physical activity (2021–2023).** PAD790Q/PAD810Q × unit (day = 7, week = 1, month = 12/52,
   year = 1/52) × minutes; moderate + 2 × vigorous. Stage 2 uses "meets 150 min/week" (yes/no).
4. **Top 20%.** Predicted risk above the survey-weighted 80th percentile (`svyquantile`, `qrule = "math"`).
5. **Odds ratios per SD.** Scaled by the 2017–2018 survey-weighted SD in both cycles, so the cycles are comparable.
6. **Sparse categories.** Race/ethnicity (an adjustment variable) is collapsed 6 → 4 → 3 → 2 groups while
   any race × group cell has fewer than 10 participants. A categorical exposure with fewer than 5 in any
   category × group cell is combined (alcohol: any vs none; smoking: ever vs never) or, if still sparse,
   reported as not estimable. Each result row records the coding used.
7. **140/90 sensitivity analysis.** The 130/80 risk model and top 20% are kept; only the outcome is redefined.
8. **Matching.** 1:2 greedy nearest-neighbour matching on the logit propensity score (age, BMI, sex,
   race/ethnicity, education, log survey weight), caliper 0.2 SD, without replacement; balance accepted
   when every standardised mean difference is below 0.1.
9. **XGBoost.** Tuned once by 5-fold cross-validation (weighted log-loss) over depth 1–4 and minimum child
   weight 1–20, learning rate 0.05, with early stopping; those settings are fixed inside the bootstrap.
10. **Bootstrap.** Optimism-correction resamples enter the model fits as frequency weights rather than
    duplicated rows.
11. **Energy adjustment.** Every Stage 2 model also adjusts for total energy intake (two-day mean kcal/day,
    entered linearly per 1,000 kcal), the multivariable nutrient density model of Willett et al. (1997);
    energy is never compared as an exposure. Matching keeps the pre-specified propensity model; energy is
    added to the balance check and as a covariate in the matched outcome models. Putting energy into the
    propensity model instead gave worse balance on energy in 2017–2018 (SMD 0.12, above the 0.1 limit); that
    alternative is rerun on every run and reported in `output/stage2_matching_balance.csv`.
12. **Exploratory nutrients.** Sodium, potassium, magnesium and calcium per 1,000 kcal, per SD of the
    2017–2018 analytic sample, energy-adjusted, one at a time and with sodium and potassium together;
    reported separately (Table 7) because of the small number of positive deviants and the number of
    comparisons. Not included in the matching or the income-interaction tests.
13. **Screening target (`12_model_checks.py`).** Adults never told they had high blood pressure (BPQ020)
    and not taking medication. In this group the outcome of Eq. (1) is elevated measured blood pressure
    (130/80 mmHg). The screening-target model uses the main model's inputs and frozen spline knots, fitted
    in the 2017–2018 screening target and applied unchanged to 2021–2023.
14. **Decision curves and replicates (`12_model_checks.py`).** Adults are flagged when predicted risk is at
    or above the threshold; the top-20% row uses the 2021–2023 cut-off rounded to 0.743. Confidence
    intervals use 500 Rao–Wu replicates shared by every quantity, drawn from seed 2026 in the same order as
    the original analysis (the 200 optimism-bootstrap draws first), so paired differences are paired.

## Outputs

`output/` holds every result table (CSV), `output/paper_tables/` the formatted publication tables, and
`output/figures/` the working figures. `output/stage2_model_log.txt` lists the adjustment set and every
formula fitted. The participant-level analytic files, predictions and fitted model objects are rebuilt by
`run_all.sh` and are not committed (see `../.gitignore`).

## Reproducibility

Every result was reproduced on two different computers with the same package versions. All numbers matched
exactly, except the EBM, where floating-point differences between processor architectures moved 2
participants across the EBM's 2021–2023 top-20% cut-off (218 vs 216 positive deviants); no conclusion changes.
