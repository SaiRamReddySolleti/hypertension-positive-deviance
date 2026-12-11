"""
12_model_checks.py
Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)

Further checks of the Stage 1 reference model, reported in the journal manuscript:

  1. Sample size for developing the main model (Riley et al., BMJ 2020;368:m441).
  2. Paired AUROC differences in 2021-2023: EBM and XGBoost minus the logistic model,
     on shared design-based bootstrap replicates.
  3. Decision-curve analysis of the logistic model in 2021-2023 (Vickers and Elkin 2006).
  4. What the predicted probability means: treatment and awareness among adults labelled
     hypertensive; the main model in untreated adults never told of high blood pressure
     (the "screening target"); and a screening-target model fitted in that group.
  5. The main model refitted and validated on the step-7 samples, before the exclusions
     for missing Stage 2 covariates.
  6. Recognition of positive deviants by each model within the high-risk group (AUROC_PD).
  7. Expected vs observed share of normotensive adults in the top 25%, 20% and 10% of risk.

Reads output/analytic_*.csv and output/stage1_predictions.csv (written by 01-03) and reuses the
model classes, folds and Rao-Wu bootstrap of 03_stage1_models.py.
Writes output/model_checks/*.csv and output/model_checks/model_checks_log.txt.

Usage:  python3 12_model_checks.py   (after 01-03; run from analysis/)
"""
from pathlib import Path
import importlib.util
import os
import time

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("stage1", HERE / "03_stage1_models.py")
s1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s1)

OUT = HERE / "output" / "model_checks"
OUT.mkdir(parents=True, exist_ok=True)
SEED = s1.SEED
B_CI = int(os.environ.get("B_CI", 500))
MODELS = s1.MODELS
LABEL = s1.MODEL_LABEL
LOG = []


def log(msg=""):
    print(msg, flush=True)
    LOG.append(msg)


def wmean(x, w):
    return float(np.sum(np.asarray(w) * np.asarray(x)) / np.sum(w))


def ci(values):
    lo, hi = np.percentile(values, [2.5, 97.5])
    return float(lo), float(hi)


def load_with_predictions(cycle):
    d = s1.load(cycle)
    pr = pd.read_csv(HERE / "output" / "stage1_predictions.csv")
    pr = pr[pr.cycle == cycle]
    cols = ["p_lr", "p_ebm", "p_xgb", "top20_lr"]
    d[cols] = d[["SEQN"]].merge(pr[["SEQN"] + cols], on="SEQN", how="left")[cols].to_numpy()
    return d


def replicates(dev, val):
    """B_CI Rao-Wu replicate weight vectors per cycle, shared by every quantity so that differences
    are paired. The random-number stream follows the order used for the published results: seed 2026,
    the 200 resampling draws of the optimism bootstrap, then the development and the validation
    replicates. Only the draws are repeated here; no model is refitted."""
    rng = np.random.default_rng(SEED)
    n = len(dev)
    for _ in range(200):
        rng.integers(0, n, n)
    reps_dev = [s1.rao_wu_weights(dev, rng) for _ in range(B_CI)]
    reps_val = [s1.rao_wu_weights(val, rng) for _ in range(B_CI)]
    return reps_dev, reps_val


def net_benefit(y, p, w, t):
    flag = p >= t
    n = np.sum(w)
    tp = np.sum(w * (flag & (y == 1))) / n
    fp = np.sum(w * (flag & (y == 0))) / n
    return tp - fp * t / (1 - t), float(np.sum(w * flag) / n)


# --------------------------------------------------------------------------- 1. sample size
def sample_size(dev):
    P = 10                                    # age, age_nl, bmi, bmi_nl, sex, 5 race/ethnicity terms
    phi = wmean(dev["htn"], dev["w"])         # weighted development prevalence
    lnl0 = phi * np.log(phi) + (1 - phi) * np.log(1 - phi)
    r2_max = 1 - np.exp(2 * lnl0)
    r2 = 0.15 * r2_max                        # conservative anticipated Cox-Snell R2
    S = 0.9
    n1 = P / ((S - 1) * np.log(1 - r2 / S))                       # shrinkage >= 0.9
    S2 = r2 / (r2 + 0.05 * r2_max)
    n2 = P / ((S2 - 1) * np.log(1 - r2 / S2))                     # optimism in Nagelkerke R2 <= 0.05
    n3 = (1.96 / 0.05) ** 2 * phi * (1 - phi)                     # intercept within +-0.05
    n_req = int(np.ceil(max(n1, n2, n3)))
    events = int(dev["htn"].sum())
    out = pd.DataFrame([{"parameters": P, "prevalence_weighted": phi, "r2cs_max": r2_max,
                         "r2cs_anticipated": r2, "n_shrinkage": n1, "n_optimism": n2, "n_intercept": n3,
                         "n_required": n_req, "n_development": len(dev), "events_development": events,
                         "events_per_parameter": events / P}])
    out.to_csv(OUT / "sample_size.csv", index=False)
    log(f"1. Sample size: prevalence {phi:.3f}, R2cs max {r2_max:.3f}, anticipated {r2:.3f}; "
        f"required n = {n_req} (criteria {n1:.0f} / {n2:.0f} / {n3:.0f}); "
        f"development n = {len(dev)} with {events} events ({events / P:.0f} per parameter)")


# ------------------------------------------------------------------- 2. paired AUROC differences
def auroc_differences(val, reps):
    rows = []
    y = val["htn"].to_numpy()
    for m in ("ebm", "xgb"):
        est = roc_auc_score(y, val[f"p_{m}"], sample_weight=val["w"]) - \
              roc_auc_score(y, val["p_lr"], sample_weight=val["w"])
        diffs = []
        for wr in reps:
            k = wr > 0
            diffs.append(roc_auc_score(y[k], val[f"p_{m}"][k], sample_weight=wr[k])
                         - roc_auc_score(y[k], val["p_lr"][k], sample_weight=wr[k]))
        lo, hi = ci(diffs)
        rows.append({"comparison": f"{LABEL[m]} minus {LABEL['lr']}", "difference": est,
                     "ci_low": lo, "ci_high": hi})
        log(f"2. AUROC 2021-2023, {LABEL[m]} - logistic: {est:+.3f} ({lo:+.3f} to {hi:+.3f})")
    pd.DataFrame(rows).to_csv(OUT / "auroc_differences.csv", index=False)


# --------------------------------------------------------------------------- 3. decision curve
def decision_curve(val, reps):
    y, p, w = val["htn"].to_numpy(), val["p_lr"].to_numpy(), val["w"].to_numpy()
    cut = round(float(s1.wquantile(p, w, 0.80)), 3)   # top-20% cut-off, as shown in the table (0.743)
    prev = wmean(y, w)
    ts = [0.05, 0.10, 0.20, 0.30, 0.33, 0.40, 0.50, 0.60, 0.70, cut, 0.80, 0.90]
    rows = []
    for t in ts:
        nb, flagged = net_benefit(y, p, w, t)
        row = {"threshold": t, "is_top20_cutoff": t == cut, "pct_flagged": 100 * flagged,
               "nb_model": nb, "nb_flag_all": prev - (1 - prev) * t / (1 - t), "nb_flag_none": 0.0}
        if t in (0.33, 0.50, cut):
            row["nb_ci_low"], row["nb_ci_high"] = ci([net_benefit(y[wr > 0], p[wr > 0], wr[wr > 0], t)[0]
                                                      for wr in reps])
        rows.append(row)
    dca = pd.DataFrame(rows)
    dca.to_csv(OUT / "decision_curve.csv", index=False)
    better = dca[(dca.threshold >= 0.10) & (dca.threshold <= 0.80)]
    ok = bool(((better.nb_model > better.nb_flag_all) & (better.nb_model > 0)).all())
    r50 = dca[dca.threshold == 0.50].iloc[0]
    rc = dca[dca.is_top20_cutoff].iloc[0]
    log(f"3. Decision curve 2021-2023: model above flag-all and flag-none at every threshold 0.10-0.80: {ok}; "
        f"NB at 0.50 = {r50.nb_model:.3f} ({r50.nb_ci_low:.3f}-{r50.nb_ci_high:.3f}) vs flag-all {r50.nb_flag_all:.3f}; "
        f"at the top-20% cut-off {rc.threshold:.3f}: {rc.nb_model:.3f} ({rc.nb_ci_low:.3f} to {rc.nb_ci_high:.3f}), "
        f"{rc.pct_flagged:.1f}% flagged")


# ------------------------------------------------------------------------ 4. reference class
def reference_class(dev, val, reps_val):
    rows = []
    for d, cyc in ((dev, "2017_2018"), (val, "2021_2023")):
        pos = d[d.htn == 1]
        top = d[d.top20_lr == 1]
        tgt = (d.ever_told_hbp == 0) & (d.med == 0)
        tt = d[tgt & (d.top20_lr == 1)]
        rows.append({"cycle": cyc,
                     "pct_treated_among_hypertensive": 100 * wmean(pos.med, pos.w),
                     "pct_told_among_hypertensive": 100 * wmean(pos.ever_told_hbp == 1, pos.w),
                     "pct_treated_in_top20": 100 * wmean(top.med, top.w),
                     "n_screening_target": int(tgt.sum()),
                     "pct_screening_target_weighted": 100 * d.w[tgt].sum() / d.w.sum(),
                     "pct_elevated_bp_in_target": 100 * wmean(d.htn[tgt], d.w[tgt]),
                     "n_target_in_top20": len(tt),
                     "mean_predicted_target_top20": wmean(tt.p_lr, tt.w),
                     "pct_elevated_target_top20": 100 * wmean(tt.htn, tt.w)})
    rc = pd.DataFrame(rows)
    rc.to_csv(OUT / "reference_class.csv", index=False)
    for r in rows:
        log(f"4. {r['cycle']}: treated {r['pct_treated_among_hypertensive']:.1f}% and told "
            f"{r['pct_told_among_hypertensive']:.1f}% of hypertensive adults; treated in top 20% "
            f"{r['pct_treated_in_top20']:.1f}%; screening target n = {r['n_screening_target']} "
            f"({r['pct_screening_target_weighted']:.1f}% weighted), elevated BP {r['pct_elevated_bp_in_target']:.1f}%; "
            f"top 20% of them: n = {r['n_target_in_top20']}, predicted {r['mean_predicted_target_top20']:.2f}, "
            f"observed {r['pct_elevated_target_top20']:.1f}%")

    # main model and a screening-target model in the 2021-2023 screening target
    tdev = dev[(dev.ever_told_hbp == 0) & (dev.med == 0)].reset_index(drop=True)
    tdev["w"] = tdev["WTDR2D"] / tdev["WTDR2D"].mean()
    st = s1.LRModel().fit(tdev)
    mask = ((val.ever_told_hbp == 0) & (val.med == 0)).to_numpy()
    tv = val[mask].reset_index(drop=True)
    tv["p_st"] = st.predict(tv)
    rows = []
    for col, name in (("p_lr", "Main logistic model (prevalence)"), ("p_st", "Screening-target model")):
        m = s1.metrics(tv.htn, tv[col], tv.w)
        reps_m = []
        for wr in reps_val:
            wt = wr[mask]
            k = wt > 0
            reps_m.append(s1.metrics(tv.htn[k], tv[col][k], wt[k]))
        row = {"model": name, "n": len(tv), "observed_pct": 100 * wmean(tv.htn, tv.w),
               "mean_predicted": wmean(tv[col], tv.w)}
        for k_ in ("auroc", "cal_slope", "oe_ratio"):
            lo, hi = ci([r[k_] for r in reps_m])
            row.update({k_: m[k_], f"{k_}_ci_low": lo, f"{k_}_ci_high": hi})
        cut = s1.wquantile(tv[col], tv.w, 0.80)
        top = tv[tv[col] > cut]
        row.update({"top20_mean_predicted": wmean(top[col], top.w), "top20_observed_pct": 100 * wmean(top.htn, top.w)})
        rows.append(row)
        log(f"4. Screening target 2021-2023 (n = {len(tv)}, {row['observed_pct']:.1f}% elevated BP), {name}: "
            f"mean predicted {row['mean_predicted']:.3f}; AUROC {row['auroc']:.3f} ({row['auroc_ci_low']:.3f}-"
            f"{row['auroc_ci_high']:.3f}); slope {row['cal_slope']:.2f} ({row['cal_slope_ci_low']:.2f}-"
            f"{row['cal_slope_ci_high']:.2f}); O/E {row['oe_ratio']:.2f} ({row['oe_ratio_ci_low']:.2f}-"
            f"{row['oe_ratio_ci_high']:.2f}); own top 20%: predicted {row['top20_mean_predicted']:.2f}, "
            f"observed {row['top20_observed_pct']:.1f}%")
    pd.DataFrame(rows).to_csv(OUT / "screening_target_models.csv", index=False)


# --------------------------------------------------------------------------- 5. step-7 samples
def step7_samples():
    ds = []
    for cyc in ("2017_2018", "2021_2023"):
        d = pd.read_csv(HERE / "output" / f"analytic_{cyc}.csv")
        d = d[d["step7"] == 1].reset_index(drop=True)
        d["w"] = d["WTDR2D"] / d["WTDR2D"].mean()
        ds.append(d)
    dev7, val7 = ds
    mod = s1.LRModel().fit(dev7)               # same frozen knots as the main model
    m = s1.metrics(val7["htn"], mod.predict(val7), val7["w"])
    pd.DataFrame([{"n_development": len(dev7), "n_validation": len(val7), **{f"val_{k}": v for k, v in m.items()}}]) \
        .to_csv(OUT / "step7_sensitivity.csv", index=False)
    log(f"5. Step-7 samples ({len(dev7)} and {len(val7)} adults): validation AUROC {m['auroc']:.3f}, "
        f"slope {m['cal_slope']:.2f}")


# ------------------------------------------------------------------ 6. recognition of deviants
def pd_recognition(dev, val, reps_dev, reps_val):
    # 2017-2018: ten-fold out-of-fold predictions with the folds of 03_stage1_models.py
    s1.XGBModel.params = pd.read_json(HERE / "output" / "stage1_xgb_params.json", typ="series").to_dict()
    for m in MODELS:
        oof = np.zeros(len(dev))
        for tr, te in StratifiedKFold(10, shuffle=True, random_state=SEED).split(dev, dev["htn"]):
            mod = s1.MODEL_CLASS[m]().fit(dev.iloc[tr].reset_index(drop=True))
            oof[te] = mod.predict(dev.iloc[te].reset_index(drop=True))
        dev[f"oof_{m}"] = oof
        val[f"oof_{m}"] = val[f"p_{m}"]        # 2021-2023: unchanged models
    rows = []
    for d, cyc, reps in ((dev, "2017_2018", reps_dev), (val, "2021_2023", reps_val)):
        g = (d["top20_lr"] == 1).to_numpy()   # high-risk group defined by the main model
        y = d["htn"].to_numpy()[g]
        for m in MODELS:
            p = d[f"oof_{m}"].to_numpy()[g]
            est = roc_auc_score(y, p, sample_weight=d["w"].to_numpy()[g])
            vals = []
            for wr in reps:
                wg = wr[g]
                k = wg > 0
                vals.append(roc_auc_score(y[k], p[k], sample_weight=wg[k]))
            lo, hi = ci(vals)
            rows.append({"cycle": cyc, "model": LABEL[m], "n_pd": int((y == 0).sum()), "n_comparison": int((y == 1).sum()),
                         "auroc_pd": est, "ci_low": lo, "ci_high": hi})
            log(f"6. AUROC_PD {cyc}, {LABEL[m]}: {est:.2f} ({lo:.2f}-{hi:.2f})")
    pd.DataFrame(rows).to_csv(OUT / "pd_recognition.csv", index=False)


# ------------------------------------------------------------- 7. expected vs observed share
def expected_vs_observed(dev, val):
    rows = []
    for d, cyc in ((dev, "2017_2018"), (val, "2021_2023")):
        for share in (0.25, 0.20, 0.10):
            cut = s1.wquantile(d["p_lr"], d["w"], 1 - share)
            g = d[d["p_lr"] > cut]
            rows.append({"cycle": cyc, "top_share": share, "n": len(g), "n_normotensive": int((g.htn == 0).sum()),
                         "expected_normotensive_pct": 100 * (1 - wmean(g.p_lr, g.w)),
                         "observed_normotensive_pct": 100 * wmean(g.htn == 0, g.w)})
            r = rows[-1]
            log(f"7. {cyc} top {int(share * 100)}%: expected {r['expected_normotensive_pct']:.1f}%, "
                f"observed {r['observed_normotensive_pct']:.1f}% normotensive (n = {r['n']})")
    pd.DataFrame(rows).to_csv(OUT / "expected_vs_observed.csv", index=False)


def main():
    t0 = time.time()
    dev, val = load_with_predictions("2017_2018"), load_with_predictions("2021_2023")
    reps_dev, reps_val = replicates(dev, val)
    sample_size(dev)
    auroc_differences(val, reps_val)
    decision_curve(val, reps_val)
    reference_class(dev, val, reps_val)
    step7_samples()
    pd_recognition(dev, val, reps_dev, reps_val)
    expected_vs_observed(dev, val)
    log(f"Done in {time.time() - t0:.0f}s ({B_CI} design-based bootstrap replicates)")
    (OUT / "model_checks_log.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
