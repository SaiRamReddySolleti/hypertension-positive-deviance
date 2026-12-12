# Identifying Positive Deviance in Hypertension Risk

**Who stays normotensive when a model says they shouldn't, and does their diet explain it?**

About half of U.S. adults have hypertension. This project uses explainable machine learning on two cycles
of the National Health and Nutrition Examination Survey (NHANES) to find *positive deviants*: adults in the
top 20% of predicted risk whose blood pressure is still normal. It then tests whether their diet and
lifestyle set them apart from equally high-risk adults who did develop hypertension.

`Python` · `R (survey)` · `scikit-learn` · `XGBoost` · `InterpretML (EBM)` · `SHAP` · `pandas` · `matplotlib`

## At a glance

| | |
|---|---|
| Data | 7,193 adults in two nationally representative NHANES cycles: 3,547 (2017–2018, development) and 3,646 (Aug 2021–Aug 2023, validation and replication) |
| Risk model | Survey-weighted spline logistic regression on age, sex, race/ethnicity and BMI |
| Temporal validation | **AUROC 0.787** (95% CI 0.767–0.804), Brier 0.188, calibration slope 0.94, applied unchanged with no recalibration |
| ML comparison | EBM 0.791 and XGBoost 0.789 in validation: at most **+0.004 AUROC** over the logistic model |
| Positive deviants | **19% and 22%** of high-risk adults stayed normotensive (168 and 241 people) |
| Main finding | No measured dietary factor clearly separated them; sodium-to-potassium ratio pointed the protective way in both cycles (OR per SD 0.82 and 0.83, CIs crossing 1) |

## Approach

![Study design](figures/Figure1_study_design.png)

**Stage 1: expected risk.** A survey-weighted logistic regression with restricted cubic splines predicts
hypertension (≥130/80 mmHg or medication, 2017 ACC/AHA) from four non-behavioural predictors only, so that
diet and lifestyle are never counted twice. An Explainable Boosting Machine and XGBoost are fitted as
comparison models. All three are evaluated with an optimism-corrected bootstrap (200 refits), 10-fold
cross-validation and design-based confidence intervals, then applied unchanged to the later, redesigned
2021–2023 cycle.

**Stage 2: positive deviance.** Within the top 20% of predicted risk, survey-weighted logistic regression
compares normotensive adults (positive deviants) with hypertensive adults on sodium-to-potassium ratio, fibre,
saturated fat, DASH score, alcohol, leisure-time activity and smoking, adjusted for age, sex, race/ethnicity,
BMI, education and total energy intake. The analysis is repeated by income (poverty-income ratio below and
above 1.3) and in eight sensitivity analyses: a comparison group never told of high blood pressure, 1:2
propensity-score matching, a 140/90 mmHg threshold, top 20% defined by the EBM and by XGBoost, top 10% and
top 25%, and the 2017–2018 cut-off applied to 2021–2023.

NHANES survey weights, strata and PSUs are used throughout. Reporting follows TRIPOD+AI and STROBE.

## Results

**The four-predictor model transports.** Development AUROC was 0.791 after optimism correction; in
2021–2023 it was 0.787 with calibration intercept 0.01 and slope 0.94. Age dominated every model (XGBoost
mean |SHAP| 0.95), followed by BMI, sex and race/ethnicity.

![Calibration](figures/Figure3_calibration.png)

**Boosting adds little accuracy but changes who gets labelled.** The EBM and XGBoost matched the
logistic model's discrimination (gain ≤ 0.004 AUROC, overlapping CIs), but the positive deviants they
selected overlapped with the logistic model's by a Jaccard index of only 0.56–0.66. Models with near-identical
AUROC disagree on *who* beat their risk, so the risk model is treated as a sensitivity analysis rather than
a detail.

**The model's probability needs its reference class.** About half of the adults labelled hypertensive were
treated, so the model estimates the chance of *having or being treated for* hypertension. In untreated
2021–2023 adults never told of high blood pressure it overestimated the chance of elevated blood pressure
(observed/expected 0.71); a model fitted in that group ranked equally well and was calibrated (O/E 1.06).
In decision-curve analysis the main model beat flagging everyone or no one at every threshold from 0.10 to
0.80. No model separated positive deviants from their hypertensive peers well (AUROC 0.53–0.61 within the
high-risk group). These checks are in `analysis/12_model_checks.py`.

**Diet did not explain staying normotensive.**

![Odds ratios](figures/Figure4_positive_deviance_odds_ratios.png)

- Sodium-to-potassium ratio: OR per SD 0.82 (0.62–1.10) and 0.83 (0.65–1.05), below 1 in both cycles, never conclusive.
- Fibre, saturated fat and DASH score: odds ratios close to 1.
- Meeting 150 min/week of leisure-time activity: 1.31 (1.00–1.70) in 2021–2023, holding after matching (1.39, 1.02–1.89).
- Current smoking: 1.69 (1.08–2.64) in 2021–2023. This is read as a marker of diagnosis and treatment patterns, not protection.
- No income × exposure interaction replicated across cycles.

**Both groups are far from dietary targets.** Mean sodium was 3,100–3,558 mg/day against a WHO limit of
2,000 mg; potassium, fibre and saturated fat fell short in the same way. Population-wide dietary
improvement, not a positive-deviant diet to copy, is the message the data support.

![Dietary benchmarks](figures/Figure5_dietary_benchmarks.png)

**Limitations.** Cross-sectional design, single-visit blood pressure, recall-based sodium and potassium,
self-reported lifestyle, about 170–240 positive deviants per cycle (odds ratios beyond roughly 0.72 or 1.4
detectable with 80% power), unadjusted p-values across many estimates, and instrument changes between cycles.

## Repository layout

```
├── analysis/            12 scripts + run_all.sh (Python and R), see analysis/README.md
│   └── output/          every result table (CSV), paper_tables/ (Tables 1–7, S1–S7) and model_checks/
├── data/                download_nhanes.sh and a description of the 18 NHANES files
├── figures/             Figures 1–6 and S1–S2 at 300 dpi
├── reports/             Results_Tables_and_Figures.docx: every table and figure, captioned
├── LICENSE              MIT License (code)
└── requirements.txt
```

## Reproduce

```bash
bash data/download_nhanes.sh        # 18 public-use files from CDC/NCHS, ~51 MB
pip install -r requirements.txt     # Python 3.10+
cd analysis && bash run_all.sh      # needs R 4.x with the survey package; ~5 min
```

Random seeds are fixed (2026). Every number was reproduced exactly on two different computers, except two
participants who crossed the EBM's 2021–2023 cut-off because of floating-point differences between processor
architectures; no conclusion changes.

## Team

- Joshua Nathaniel Burgos
- Tristan Lorenz Norwood
- Rishita Priya Penumaka
- Sai Ram Reddy Solleti

A study nutritionist specified the dietary exposures and reviewed the dietary findings.

## Data and ethics

All data are public-use files from the National Center for Health Statistics. NHANES protocols are approved
by the NCHS Research Ethics Review Board and all participants gave written informed consent. This secondary
analysis used only de-identified data and involved no contact with participants.

## License

The code in this repository is released under the MIT License (see `LICENSE`). The NHANES data are
public-use files from the National Center for Health Statistics; they are not included here and are
downloaded by `data/download_nhanes.sh`.
