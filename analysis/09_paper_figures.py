"""
09_paper_figures.py
Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)

Draws the two diagram figures (study design, participant flow) and collects
every figure for the paper, numbered, at 300 dpi, into
../figures/:

  Figure 1  Study design
  Figure 2  Participant flow, both cycles
  Figure 3  Calibration of the three risk models (development and validation)
  Figure 4  Odds ratios of being a positive deviant (main and unaware comparison)
  Figure 5  Intake against dietary benchmarks
  Figure 6  Age and BMI contributions in the three risk models
  Figure S1 Distribution of predicted risk with the top-20% cut-off
  Figure S2 Odds ratios by income level

Usage:  python3 09_paper_figures.py    (after 01-08; run from analysis/)
"""
from pathlib import Path
import shutil

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
FIG = OUT / "figures"
DEST = HERE.parent / "figures"
DEST.mkdir(parents=True, exist_ok=True)
INK, INK2, EDGE = "#0b0b0b", "#52514e", "#8a8984"
ACCENT, ACCENT_FILL = "#2a78d6", "#e7f1fb"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})


def box(ax, x, y, w, h, lines, accent=False, bold_first=True, size=9.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                                linewidth=1.6 if accent else 1.0,
                                edgecolor=ACCENT if accent else EDGE,
                                facecolor=ACCENT_FILL if accent else "white"))
    n = len(lines)
    for i, t in enumerate(lines):
        ax.text(x + 2, y + h - (h / (n + 1)) * (i + 1), t, va="center", ha="left",
                fontsize=size if i else size + 0.5, fontweight="bold" if (i == 0 and bold_first) else "normal",
                color=INK if i == 0 else INK2)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=EDGE, lw=1.0, shrinkA=0, shrinkB=0))


def study_design():
    fig, ax = plt.subplots(figsize=(10, 7.6))
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    ax.text(0, 98, "Development (NHANES 2017–2018)", fontsize=10.5, color=INK2, va="top")
    ax.text(53, 98, "Temporal validation and replication (Aug 2021–Aug 2023)", fontsize=10.5, color=INK2, va="top")
    L, R, W = 0, 53, 45
    box(ax, L, 84, W, 9, ["Analytic sample", "Adults 20+, examined, two reliable dietary recalls"])
    box(ax, R, 84, W, 9, ["Analytic sample", "Same eligibility criteria, applied in the same order"])
    box(ax, L, 63, W, 16, ["Stage 1: expected-risk model", "Survey-weighted logistic regression (main)",
                           "EBM and XGBoost (comparison models)", "Predictors: age, sex, race/ethnicity, BMI"])
    box(ax, R, 63, W, 16, ["Temporal validation", "Stage 1 models applied unchanged",
                           "AUROC, Brier score, calibration", "No refitting or recalibration"])
    arrow(ax, L + W, 71, R, 71)
    ax.text((L + W + R) / 2, 72.5, "unchanged", ha="center", fontsize=8.5, color=INK2)
    box(ax, L, 51, W, 7, ["Top 20% of predicted risk"])
    box(ax, R, 51, W, 7, ["Top 20% of predicted risk"])
    for x0 in (L, R):
        box(ax, x0, 38, 21.5, 9, ["Positive deviants", "Normotensive"], accent=True)
        box(ax, x0 + 23.5, 38, 21.5, 9, ["Comparison group", "Hypertensive"])
    box(ax, L, 12, W, 21, ["Stage 2: positive-deviance analysis", "Outcome: positive-deviant status",
                           "Exposures: Na:K ratio, fibre, saturated fat,", "DASH score, alcohol, activity, smoking",
                           "Exploratory: Na, K, Mg, Ca per 1,000 kcal",
                           "Adjusted for age, sex, race/ethnicity, BMI,",
                           "education, total energy; also by income"], size=9)
    box(ax, R, 12, W, 21, ["Replication of Stage 2", "Same exposures, adjustment and models",
                           "Repeated within the two income levels", "Sensitivity analyses repeated"])
    for x0 in (L, R):
        cx = x0 + W / 2
        arrow(ax, cx, 84, cx, 79); arrow(ax, cx, 63, cx, 58)
        arrow(ax, x0 + 10.75, 51, x0 + 10.75, 47); arrow(ax, x0 + 34.25, 51, x0 + 34.25, 47)
        arrow(ax, x0 + 10.75, 38, x0 + 10.75, 33); arrow(ax, x0 + 34.25, 38, x0 + 34.25, 33)
    ax.add_patch(FancyBboxPatch((L, 0), R + W, 8.5, boxstyle="round,pad=0,rounding_size=1.2",
                                linewidth=1.0, edgecolor=EDGE, facecolor="#f4f3f0"))
    ax.text(L + 2, 5.6, "Nutrition review", fontsize=10, fontweight="bold", color=INK, va="center")
    ax.text(L + 2, 2.6, "Specifies the dietary variables, checks the dietary data for both cycles, "
            "and interprets the dietary findings (Objective 7)", fontsize=9, color=INK2, va="center")
    fig.tight_layout()
    fig.savefig(DEST / "Figure1_study_design.png", dpi=300)
    plt.close(fig)


def participant_flow():
    flow = pd.read_csv(OUT / "flow_counts.csv")
    c1 = pd.read_csv(OUT / "checkpoint1_top20_counts.csv")
    c1 = c1[(c1.model == "Logistic regression (main)") & (c1.income == "All")].set_index("cycle")
    labels = {0: "All NHANES participants", 1: "Aged 20 years or older", 2: "Interviewed and examined at the MEC",
              3: "Not pregnant at the examination", 4: "Valid oscillometric BP and known medication status",
              5: "Reliable 24-hour recalls on both days",
              6: "Plausible energy intake (women 500–3,500; men 800–4,200 kcal/day)", 7: "BMI available",
              8: "Education, alcohol, physical activity and smoking available"}
    n = {(r.cycle, r.step): r.n_remaining for r in flow.itertuples()}
    fig, ax = plt.subplots(figsize=(9, 11))
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    h, gap, x, w = 6.4, 2.6, 8, 84
    y = 100 - h
    for s in range(9):
        lines = [labels[s] if s == 0 else f"{s}. {labels[s]}",
                 f"2017–2018: n = {n[('2017_2018', s)]:,}        2021–2023: n = {n[('2021_2023', s)]:,}"]
        box(ax, x, y, w, h, lines, size=9, bold_first=(s == 0))
        if s < 8:
            arrow(ax, 50, y, 50, y - gap)
        y -= h + gap
    arrow(ax, 50, y + h + gap, 50, y + h)
    box(ax, x, y, w, h, ["Analytic sample",
                         f"2017–2018: n = {n[('2017_2018', 8)]:,}        2021–2023: n = {n[('2021_2023', 8)]:,}"], accent=True)
    arrow(ax, 50, y, 50, y - gap)
    y -= h + gap
    box(ax, x, y, w, h, ["Top 20% of predicted risk (Stage 1)",
                         f"2017–2018: n = {c1.loc['2017_2018', 'n_top20']:,}        "
                         f"2021–2023: n = {c1.loc['2021_2023', 'n_top20']:,}"])
    y2 = y - gap - 9
    arrow(ax, 29, y, 29, y2 + 9); arrow(ax, 71, y, 71, y2 + 9)
    box(ax, x, y2, 40, 9, ["Positive deviants (normotensive)",
                           f"2017–2018: n = {c1.loc['2017_2018', 'n_positive_deviants']:,}",
                           f"2021–2023: n = {c1.loc['2021_2023', 'n_positive_deviants']:,}"], accent=True, size=9)
    box(ax, x + 44, y2, 40, 9, ["Comparison group (hypertensive)",
                                f"2017–2018: n = {c1.loc['2017_2018', 'n_comparison']:,}",
                                f"2021–2023: n = {c1.loc['2021_2023', 'n_comparison']:,}"], size=9)
    ax.set_ylim(y2 - 1, 100)
    fig.tight_layout()
    fig.savefig(DEST / "Figure2_participant_flow.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    study_design()
    participant_flow()
    copies = {"fig_calibration.png": "Figure3_calibration.png",
              "fig_forest_main.png": "Figure4_positive_deviance_odds_ratios.png",
              "fig_benchmarks.png": "Figure5_dietary_benchmarks.png",
              "fig_shape_comparison.png": "Figure6_model_shapes_age_bmi.png",
              "fig_risk_distribution.png": "FigureS1_predicted_risk_distribution.png",
              "fig_forest_income.png": "FigureS2_odds_ratios_by_income.png"}
    for src, dst in copies.items():
        shutil.copyfile(FIG / src, DEST / dst)
    print("Figures written to", DEST, ":", sorted(p.name for p in DEST.glob("*.png")))
