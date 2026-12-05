"""
07_stage2_figures.py
Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)

Figures for Stage 2 and Objective 7, drawn from the CSVs written by
06_stage2_positive_deviance.R:
  fig_forest_main.png      odds ratios of being a positive deviant, single-exposure models,
                           main analysis and unaware-only comparison, both cycles
  fig_forest_income.png    the same by income level (exploratory)
  fig_benchmarks.png       mean intake as % of its benchmark, positive deviants vs comparison

Usage:  python3 07_stage2_figures.py      (after 06; run from analysis/)
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path(__file__).resolve().parent / "output"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
C1, C2 = "#2a78d6", "#eb6834"          # categorical slots 1 and 2
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": INK})

res = pd.read_csv(OUT / "stage2_results.csv")

LABEL = {
    "na_k_ratio_z": "Na:K ratio, per SD", "fibre_per1000_z": "Fibre /1,000 kcal, per SD",
    "satfat_per1000_z": "Saturated fat /1,000 kcal, per SD", "dash_score_z": "DASH score, per SD",
    "alcohol2Drinker": "Any drinking vs none", "alcoholModerate": "Moderate drinking vs none",
    "alcoholHeavy": "Heavy drinking vs none", "pa_meetsMeets 150 min/wk": "Meets 150 min/wk activity",
    "smokingFormer": "Former vs never smoker", "smokingCurrent": "Current vs never smoker",
    "smoking2Ever": "Ever vs never smoker",
}
ORDER = list(LABEL)


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def forest(panels, fname, title):
    """panels: list of (panel title, filter dict). Two series per panel = the two cycles."""
    sub = res[res["model"] == "single exposure"]
    terms = [t for t in ORDER if t in set(sub["term"])]
    y = np.arange(len(terms))[::-1]
    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels) + 1.6, 0.42 * len(terms) + 1.9), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, (ptitle, flt) in zip(axes, panels):
        ax.axvline(1, color=INK2, lw=1)
        for k, (cyc, col, lab) in enumerate((("2017_2018", C1, "2017–2018"), ("2021_2023", C2, "2021–2023"))):
            g = sub[(sub.cycle == cyc)].copy()
            for key, val in flt.items():
                g = g[g[key] == val]
            g = g.set_index("term")
            off = 0.14 if k == 0 else -0.14
            for t, yy in zip(terms, y):
                if t in g.index and pd.notna(g.loc[t, "OR"]):
                    r = g.loc[t]
                    lo, hi = max(r.lower, 0.05), min(r.upper, 20)
                    ax.plot([lo, hi], [yy + off] * 2, color=col, lw=2, solid_capstyle="round")
                    ax.plot(r.OR, yy + off, "o", ms=7, color=col, markeredgecolor="white", markeredgewidth=1.2,
                            label=lab if t == next(tt for tt in terms if tt in g.index and pd.notna(g.loc[tt, "OR"])) else None)
        n = sub[sub.cycle == "2017_2018"]
        for key, val in flt.items():
            n = n[n[key] == val]
        ax.set_xscale("log")
        ax.set_xlim(0.05, 20)
        ax.set_xticks([0.05, 0.1, 0.25, 0.5, 1, 2, 4, 10, 20])
        ax.set_xticklabels(["0.05", "0.1", "0.25", "0.5", "1", "2", "4", "10", "20"])
        ax.set_title(ptitle, fontsize=10.5, loc="left")
        ax.set_xlabel("Odds ratio of being a positive deviant (95% CI)", fontsize=9)
        _style(ax)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([LABEL[t] for t in terms], fontsize=9)
    axes[0].legend(frameon=False, fontsize=9, loc="lower left")
    fig.text(0.01, 0.985, title, ha="left", va="top", fontsize=12, fontweight="bold")
    fig.text(0.01, 0.005, "Survey-weighted logistic regression within the top 20% of predicted risk; each exposure "
             "adjusted for age, BMI, sex, race/ethnicity, education and total energy intake.\nIntervals clipped at 0.05–20; "
             "a missing estimate had fewer than 5 participants in a category.",
             fontsize=7.5, color=INK2, linespacing=1.4)
    fig.tight_layout(rect=(0, 0.045, 1, 0.94))
    fig.savefig(FIG / fname, dpi=300)
    plt.close(fig)


def benchmarks():
    b = pd.read_csv(OUT / "stage2_nutrition_benchmarks.csv")
    rows = [("sodium_pct_bench", "Sodium\n(% of WHO limit 2,000 mg)"),
            ("potassium_pct_bench", "Potassium\n(% of WHO target 3,510 mg)"),
            ("fibre_pct_bench", "Fibre\n(% of 28 g women / 38 g men)"),
            ("dash_pct_bench", "DASH score\n(% of accordance 4.5)")]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    y = np.arange(len(rows))[::-1]
    for ax, cyc, title in zip(axes, ("2017_2018", "2021_2023"), ("2017–2018", "2021–2023")):
        ax.axvline(100, color=INK2, lw=1, ls="--")
        for grp, col, off in (("Positive deviants", C1, 0.12), ("Comparison", C2, -0.12)):
            g = b[(b.cycle == cyc) & (b.group == grp)].set_index("variable")
            for (v, _), yy in zip(rows, y):
                est, se = g.loc[v, "estimate"], g.loc[v, "se"]
                ax.plot([est - 1.96 * se, est + 1.96 * se], [yy + off] * 2, color=col, lw=2)
                ax.plot(est, yy + off, "o", ms=7, color=col, markeredgecolor="white", markeredgewidth=1.2,
                        label=grp if v == rows[0][0] else None)
        ax.set_xlim(0, 200)
        ax.set_title(title, fontsize=10.5, loc="left")
        ax.set_xlabel("Weighted mean intake, % of benchmark (95% CI)", fontsize=9)
        _style(ax)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([r[1] for r in rows], fontsize=9)
    axes[1].legend(frameon=False, fontsize=9, loc="lower right")
    fig.text(0.01, 0.985, "Both groups fall far short of the sodium, potassium, fibre and DASH benchmarks",
             ha="left", va="top", fontsize=12, fontweight="bold")
    fig.text(0.01, 0.005, "Dashed line = benchmark (100%). Sodium: lower is better; others: higher is better. "
             "Top 20% of predicted risk, main logistic model.", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.9))
    fig.savefig(FIG / "fig_benchmarks.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    forest([("Main analysis", {"analysis": "main", "income": "All"}),
            ("Comparison group never told of high BP", {"analysis": "sensitivity: unaware comparison group"})],
           "fig_forest_main.png", "Diet and lifestyle odds ratios for remaining normotensive at high predicted risk")
    forest([("PIR below 1.3", {"analysis": "income-stratified", "income": "PIR<1.3"}),
            ("PIR 1.3 or above", {"analysis": "income-stratified", "income": "PIR>=1.3"})],
           "fig_forest_income.png", "By income level (exploratory: 23 and 31 low-income positive deviants)")
    benchmarks()
    print("figures written:", [p.name for p in sorted(FIG.glob("fig_*.png"))])
