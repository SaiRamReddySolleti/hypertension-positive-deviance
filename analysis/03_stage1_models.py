"""
03_stage1_models.py
Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)

Stage 1 comparison models and evaluation (Sections 2.7, 2.10 and 2.11):

  * Main model: survey-weighted logistic regression (fitted in R by
    02_stage1_logistic.R; re-fitted here only inside the bootstrap, with the
    same frozen spline knots, and checked against the R predictions).
  * Comparison model 1: Explainable Boosting Machine (InterpretML).
  * Comparison model 2: XGBoost, with TreeSHAP for interpretation.
    Both use the same four predictors (age, sex, race/ethnicity, BMI) and the
    two-day dietary weight WTDR2D as the sample weight.

  Evaluation, survey-weighted, for all three models:
    AUROC, Brier score, calibration intercept (calibration-in-the-large) and
    slope, observed/expected ratio, calibration by decile, and calibration
    within the top 20% of predicted risk.
    - 2017-2018: apparent performance corrected for optimism by bootstrap
      (Harrell; B = 200, every model refitted in each resample; resampling counts
      enter as frequency weights rather than duplicated rows), with 10-fold
      cross-validated performance as a cross-check.
    - 2021-2023: temporal validation, models applied unchanged.
    - 95% CIs: design-based bootstrap of PSUs within strata (Rao-Wu, 500 reps).
  Top-20% risk group per model (survey-weighted 80th percentile), positive
  deviants and comparison participants, Jaccard overlap between models.

Usage:  python3 03_stage1_models.py   (after 01 and 02; run from analysis/)
"""
from pathlib import Path
import json
import os
import pickle
import time
import warnings

import numpy as np
import pandas as pd
import xgboost as xgb
from interpret.glassbox import ExplainableBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

SEED = 2026
B_OPTIMISM = int(os.environ.get("B_OPT", 200))      # bootstrap resamples for optimism correction
B_CI = int(os.environ.get("B_CI", 500))            # design-based bootstrap replicates for confidence intervals
RACE_LEVELS = ["NH White", "Mexican American", "Other Hispanic", "NH Black", "NH Asian", "Other/multiracial"]
MODELS = ["lr", "ebm", "xgb"]
MODEL_LABEL = {"lr": "Logistic regression (main)", "ebm": "EBM", "xgb": "XGBoost"}


# --------------------------------------------------------------------------- data
def load(cycle):
    d = pd.read_csv(OUT / f"analytic_{cycle}.csv")
    d = d[d["in_analysis"] == 1].reset_index(drop=True)
    d["w"] = d["WTDR2D"] / d["WTDR2D"].mean()          # normalised analysis weight
    return d


def rcs3(x, k):
    p3 = lambda u: np.clip(u, 0, None) ** 3
    return (p3(x - k[0]) - p3(x - k[1]) * (k[2] - k[0]) / (k[2] - k[1])
            + p3(x - k[2]) * (k[1] - k[0]) / (k[2] - k[1])) / (k[2] - k[0]) ** 2


KNOTS = pd.read_csv(OUT / "stage1_lr_knots.csv")
K_AGE = KNOTS.query("variable == 'age'")["value"].to_numpy()
K_BMI = KNOTS.query("variable == 'bmi'")["value"].to_numpy()


def X_lr(d):
    X = pd.DataFrame({"age": d["age"], "age_nl": rcs3(d["age"].to_numpy(), K_AGE),
                      "bmi": d["bmi"], "bmi_nl": rcs3(d["bmi"].to_numpy(), K_BMI),
                      "female": d["female"]})
    for r in RACE_LEVELS[1:]:
        X[f"race_{r}"] = (d["race"] == r).astype(float)
    return X


def X_ebm(d):
    return pd.DataFrame({"age": d["age"], "bmi": d["bmi"],
                         "sex": np.where(d["female"] == 1, "Female", "Male"), "race": d["race"]})


def X_xgb(d):
    X = pd.DataFrame({"age": d["age"], "bmi": d["bmi"], "female": d["female"]})
    for r in RACE_LEVELS:
        X[f"race_{r}"] = (d["race"] == r).astype(float)
    return X


# ------------------------------------------------------------------------- models
class LRModel:
    """Weighted logistic MLE; point estimates identical to svyglm()."""
    def fit(self, d):
        self.m = LogisticRegression(penalty=None, max_iter=5000, tol=1e-10)
        self.m.fit(X_lr(d), d["htn"], sample_weight=d["w"])
        return self

    def predict(self, d):
        return self.m.predict_proba(X_lr(d))[:, 1]


class EBMModel:
    def fit(self, d):
        self.m = ExplainableBoostingClassifier(random_state=SEED, n_jobs=2)
        self.m.fit(X_ebm(d), d["htn"], sample_weight=d["w"])
        return self

    def predict(self, d):
        return self.m.predict_proba(X_ebm(d))[:, 1]


class XGBModel:
    params = None   # set once by tune_xgb() on the development data

    def fit(self, d):
        p = dict(self.params)
        n_rounds = p.pop("n_rounds")
        dtrain = xgb.DMatrix(X_xgb(d), label=d["htn"], weight=d["w"])
        self.m = xgb.train(p, dtrain, num_boost_round=n_rounds)
        return self

    def predict(self, d):
        return self.m.predict(xgb.DMatrix(X_xgb(d)))


MODEL_CLASS = {"lr": LRModel, "ebm": EBMModel, "xgb": XGBModel}


def tune_xgb(d):
    """5-fold CV (weighted log-loss) over a small grid; early stopping sets the rounds."""
    dtrain = xgb.DMatrix(X_xgb(d), label=d["htn"], weight=d["w"])
    base = {"objective": "binary:logistic", "eval_metric": "logloss", "eta": 0.05,
            "subsample": 0.8, "colsample_bytree": 1.0, "lambda": 1.0,
            "tree_method": "hist", "seed": SEED, "nthread": 2}
    folds = list(StratifiedKFold(5, shuffle=True, random_state=SEED).split(d, d["htn"]))
    rows = []
    for depth in (1, 2, 3, 4):
        for mcw in (1, 5, 10, 20):
            p = {**base, "max_depth": depth, "min_child_weight": mcw}
            cv = xgb.cv(p, dtrain, num_boost_round=3000, folds=folds,
                        early_stopping_rounds=100, verbose_eval=False)
            rows.append({"max_depth": depth, "min_child_weight": mcw,
                         "n_rounds": len(cv), "cv_logloss": cv["test-logloss-mean"].iloc[-1]})
    grid = pd.DataFrame(rows).sort_values("cv_logloss")
    grid.to_csv(OUT / "stage1_xgb_tuning_grid.csv", index=False)
    best = grid.iloc[0]
    params = {**base, "max_depth": int(best.max_depth), "min_child_weight": float(best.min_child_weight),
              "n_rounds": int(best.n_rounds)}
    return params


# ------------------------------------------------------------------------ metrics
def _logit(p):
    p = np.clip(p, 1e-8, 1 - 1e-8)
    return np.log(p / (1 - p))


def _wlogit_fit(y, X, w, offset=None, iters=50):
    """Weighted logistic regression by Newton-Raphson (for calibration)."""
    beta = np.zeros(X.shape[1])
    off = np.zeros(len(y)) if offset is None else offset
    for _ in range(iters):
        eta = X @ beta + off
        mu = 1 / (1 + np.exp(-eta))
        g = X.T @ (w * (y - mu))
        H = (X * (w * mu * (1 - mu))[:, None]).T @ X
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return beta


def metrics(y, p, w):
    y, p, w = np.asarray(y, float), np.asarray(p, float), np.asarray(w, float)
    lp = _logit(p)
    one = np.ones((len(y), 1))
    return {
        "auroc": roc_auc_score(y, p, sample_weight=w),
        "brier": np.sum(w * (y - p) ** 2) / np.sum(w),
        "cal_intercept": _wlogit_fit(y, one, w, offset=lp)[0],
        "cal_slope": _wlogit_fit(y, np.column_stack([one, lp]), w)[1],
        "oe_ratio": np.sum(w * y) / np.sum(w * p),
    }


def wquantile(x, w, q):
    """Weighted quantile matching survey::svyquantile(qrule = 'math'):
    the smallest x whose weighted ECDF reaches q."""
    o = np.argsort(x, kind="mergesort")
    xs, cw = np.asarray(x)[o], np.cumsum(np.asarray(w)[o]) / np.sum(w)
    return xs[np.searchsorted(cw, q - 1e-12)]


def rao_wu_weights(d, rng):
    """One design-based bootstrap replicate: per stratum draw n_h - 1 PSUs with
    replacement and rescale (Rao & Wu 1988), as survey's 'subbootstrap'."""
    w = np.zeros(len(d))
    for h, g in d.groupby("SDMVSTRA"):
        psus = g["SDMVPSU"].unique()
        nh = len(psus)
        draw = rng.choice(psus, size=nh - 1, replace=True)
        counts = pd.Series(draw).value_counts()
        for psu, c in counts.items():
            idx = g.index[g["SDMVPSU"] == psu]
            w[idx] = d.loc[idx, "w"] * c * nh / (nh - 1)
    return w


# --------------------------------------------------------------------------- main
def main():
    t0 = time.time()
    dev, val = load("2017_2018"), load("2021_2023")
    rng = np.random.default_rng(SEED)

    # ---- fit the three models on 2017-2018
    XGBModel.params = tune_xgb(dev)
    json.dump(XGBModel.params, open(OUT / "stage1_xgb_params.json", "w"), indent=2)
    fitted = {m: MODEL_CLASS[m]().fit(dev) for m in MODELS}

    # main-model predictions come from R (survey::svyglm); check the Python refit matches
    pr = pd.read_csv(OUT / "pred_lr.csv")
    for d, cyc in ((dev, "2017_2018"), (val, "2021_2023")):
        r = d[["SEQN"]].merge(pr[pr.cycle == cyc], on="SEQN", how="left")["p_lr"].to_numpy()
        diff = np.max(np.abs(r - fitted["lr"].predict(d)))
        assert diff < 1e-4, f"Python logistic refit differs from R svyglm by {diff}"  # solver tolerance differs across sklearn versions
        d["p_lr"] = r
        d["p_ebm"] = fitted["ebm"].predict(d)
        d["p_xgb"] = fitted["xgb"].predict(d)
    print(f"Models fitted; Python LR matches R svyglm. XGBoost params: {XGBoost_summary()}", flush=True)

    # ---- performance: apparent, optimism-corrected, temporal validation, design-based CIs
    perf_rows = []
    app = {m: metrics(dev["htn"], dev[f"p_{m}"], dev["w"]) for m in MODELS}
    opt = {m: {k: [] for k in app[m]} for m in MODELS}
    n = len(dev)
    for b in range(B_OPTIMISM):
        # bootstrap resample expressed as frequency weights (count x survey weight) instead of
        # duplicated rows, so EBM's internal validation split never sees copies of a training row
        cnt = np.bincount(rng.integers(0, n, n), minlength=n)
        boot = dev[cnt > 0].reset_index(drop=True).copy()
        boot["w"] = boot["w"] * cnt[cnt > 0]
        for m in MODELS:
            mod = MODEL_CLASS[m]().fit(boot)
            mb = metrics(boot["htn"], mod.predict(boot), boot["w"])
            mo = metrics(dev["htn"], mod.predict(dev), dev["w"])
            for k in mb:
                opt[m][k].append(mb[k] - mo[k])
        if (b + 1) % 25 == 0:
            print(f"  optimism bootstrap {b + 1}/{B_OPTIMISM}  ({time.time() - t0:.0f}s)", flush=True)

    # cross-check: 10-fold cross-validated performance (no duplicated records, unlike the bootstrap)
    cv = {}
    for m in MODELS:
        p_cv = np.zeros(len(dev))
        for tr, te in StratifiedKFold(10, shuffle=True, random_state=SEED).split(dev, dev["htn"]):
            mod = MODEL_CLASS[m]().fit(dev.iloc[tr].reset_index(drop=True))
            p_cv[te] = mod.predict(dev.iloc[te].reset_index(drop=True))
        cv[m] = metrics(dev["htn"], p_cv, dev["w"])

    val_m = {m: metrics(val["htn"], val[f"p_{m}"], val["w"]) for m in MODELS}
    reps = {("dev", m): [] for m in MODELS} | {("val", m): [] for m in MODELS}
    for _ in range(B_CI):
        for tag, d in (("dev", dev), ("val", val)):
            wr = rao_wu_weights(d, rng)
            keep = wr > 0
            for m in MODELS:
                reps[(tag, m)].append(metrics(d["htn"][keep], d[f"p_{m}"][keep], wr[keep]))

    for m in MODELS:
        for k in app[m]:
            o = float(np.mean(opt[m][k]))
            dev_ci = np.percentile([r[k] for r in reps[("dev", m)]], [2.5, 97.5])
            val_ci = np.percentile([r[k] for r in reps[("val", m)]], [2.5, 97.5])
            perf_rows.append({"model": MODEL_LABEL[m], "metric": k,
                              "dev_apparent": app[m][k], "dev_optimism": o,
                              "dev_corrected": app[m][k] - o,
                              "dev_ci_low": dev_ci[0], "dev_ci_high": dev_ci[1],
                              "dev_cv10": cv[m][k],
                              "val_2021_2023": val_m[m][k],
                              "val_ci_low": val_ci[0], "val_ci_high": val_ci[1]})
    perf = pd.DataFrame(perf_rows)
    perf.to_csv(OUT / "stage1_performance.csv", index=False)

    # ---- top 20%, positive deviants, overlap
    count_rows, cal_rows, overlap_rows = [], [], []
    cut_dev = {m: wquantile(dev[f"p_{m}"], dev["w"], 0.80) for m in MODELS}
    for d, cyc in ((dev, "2017_2018"), (val, "2021_2023")):
        for m in MODELS:
            cut = wquantile(d[f"p_{m}"], d["w"], 0.80)
            d[f"top20_{m}"] = (d[f"p_{m}"] > cut).astype(int)
            d[f"pd_{m}"] = ((d[f"top20_{m}"] == 1) & (d["htn"] == 0)).astype(int)
            if cyc == "2021_2023":   # check: 2017-2018 cut-off applied directly
                d[f"top20dev_{m}"] = (d[f"p_{m}"] > cut_dev[m]).astype(int)
            top = d[d[f"top20_{m}"] == 1]
            wshare = d.loc[d[f"top20_{m}"] == 1, "w"].sum() / d["w"].sum()
            for inc in ("All", "PIR<1.3", "PIR>=1.3", "Missing"):
                g = top if inc == "All" else top[top["income"] == inc]
                count_rows.append({
                    "cycle": cyc, "model": MODEL_LABEL[m], "income": inc, "cutoff": cut,
                    "weighted_share_in_top20": wshare,
                    "n_top20": len(g), "n_positive_deviants": int((g["htn"] == 0).sum()),
                    "n_comparison": int((g["htn"] == 1).sum()),
                    "weighted_pct_pd": 100 * g.loc[g.htn == 0, "w"].sum() / g["w"].sum() if len(g) else np.nan})
            # calibration within the top 20% (observed vs mean predicted, weighted)
            cal_rows.append({"cycle": cyc, "model": MODEL_LABEL[m],
                             "observed_htn_top20": np.average(top["htn"], weights=top["w"]),
                             "mean_predicted_top20": np.average(top[f"p_{m}"], weights=top["w"])})
        for a, b_ in (("lr", "ebm"), ("lr", "xgb"), ("ebm", "xgb")):
            for what in ("top20", "pd"):
                A, B = d[f"{what}_{a}"] == 1, d[f"{what}_{b_}"] == 1
                overlap_rows.append({"cycle": cyc, "set": "top 20%" if what == "top20" else "positive deviants",
                                     "pair": f"{MODEL_LABEL[a]} vs {MODEL_LABEL[b_]}",
                                     "n_both": int((A & B).sum()), "n_either": int((A | B).sum()),
                                     "jaccard": (A & B).sum() / (A | B).sum()})
    pd.DataFrame(count_rows).to_csv(OUT / "stage1_top20_counts.csv", index=False)
    pd.DataFrame(cal_rows).to_csv(OUT / "stage1_top20_calibration.csv", index=False)
    pd.DataFrame(overlap_rows).to_csv(OUT / "stage1_model_overlap.csv", index=False)

    # calibration by decile of predicted risk (for the calibration plots)
    dec_rows = []
    for d, cyc in ((dev, "2017_2018"), (val, "2021_2023")):
        for m in MODELS:
            edges = [wquantile(d[f"p_{m}"], d["w"], q) for q in np.arange(0.1, 1.0, 0.1)]
            dec = np.searchsorted(edges, d[f"p_{m}"], side="left")
            for k in range(10):
                g = d[dec == k]
                if len(g):
                    dec_rows.append({"cycle": cyc, "model": MODEL_LABEL[m], "decile": k + 1, "n": len(g),
                                     "mean_predicted": np.average(g[f"p_{m}"], weights=g["w"]),
                                     "observed": np.average(g["htn"], weights=g["w"])})
    pd.DataFrame(dec_rows).to_csv(OUT / "stage1_calibration_deciles.csv", index=False)

    # ---- interpretation: EBM shape functions and XGBoost TreeSHAP
    ebm = fitted["ebm"].m
    imp = pd.DataFrame({"term": ebm.term_names_, "importance": ebm.term_importances()})
    imp.to_csv(OUT / "stage1_ebm_term_importance.csv", index=False)
    contrib = fitted["xgb"].m.predict(xgb.DMatrix(X_xgb(dev)), pred_contribs=True)
    cols = list(X_xgb(dev).columns) + ["bias"]
    shap = pd.DataFrame(contrib, columns=cols)
    shap_pred = pd.DataFrame({"age": shap["age"], "bmi": shap["bmi"], "sex": shap["female"],
                              "race": shap[[c for c in cols if c.startswith("race_")]].sum(axis=1)})
    shap_imp = (shap_pred.abs().mul(dev["w"], axis=0).sum() / dev["w"].sum()).rename("mean_abs_shap")
    shap_imp.to_frame().to_csv(OUT / "stage1_xgb_shap_importance.csv")
    shap_pred.assign(SEQN=dev["SEQN"], age_value=dev["age"], bmi_value=dev["bmi"]).to_csv(
        OUT / "stage1_xgb_shap_values_2017_2018.csv", index=False)

    # ---- save predictions, flags and fitted models
    keep = ["cycle", "SEQN", "htn", "income"] + [f"p_{m}" for m in MODELS] \
        + [f"top20_{m}" for m in MODELS] + [f"pd_{m}" for m in MODELS]
    preds = pd.concat([dev[keep], val[keep + [f"top20dev_{m}" for m in MODELS]]])
    preds.to_csv(OUT / "stage1_predictions.csv", index=False)
    with open(OUT / "stage1_models.pkl", "wb") as f:
        pickle.dump({"ebm": fitted["ebm"].m, "xgb": fitted["xgb"].m, "xgb_params": XGBModel.params,
                     "knots": {"age": K_AGE.tolist(), "bmi": K_BMI.tolist()}}, f)

    make_figures(dev, val, fitted)
    print(f"Done in {time.time() - t0:.0f}s")


def XGBoost_summary():
    p = XGBModel.params
    return f"depth {p['max_depth']}, min_child_weight {p['min_child_weight']}, eta {p['eta']}, rounds {p['n_rounds']}"


# ------------------------------------------------------------------------ figures
COL = {"lr": "#2a78d6", "ebm": "#eb6834", "xgb": "#1baf7a"}   # categorical slots 1-3
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def make_figures(dev, val, fitted):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": INK})

    # Calibration plots (deciles), development and temporal validation
    dec = pd.read_csv(OUT / "stage1_calibration_deciles.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    for ax, cyc, title in zip(axes, ("2017_2018", "2021_2023"),
                              ("Development, NHANES 2017–2018", "Temporal validation, NHANES 2021–2023")):
        ax.plot([0, 1], [0, 1], color=INK2, lw=1, ls="--", label="Perfect calibration")
        for m in MODELS:
            g = dec[(dec.cycle == cyc) & (dec.model == MODEL_LABEL[m])]
            ax.plot(g.mean_predicted, g.observed, color=COL[m], lw=2, marker="o", ms=6,
                    markeredgecolor="white", markeredgewidth=1.5, label=MODEL_LABEL[m])
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_xlabel("Mean predicted risk (decile)"); ax.set_title(title, fontsize=11, loc="left")
        _style(ax)
    axes[0].set_ylabel("Observed hypertension (weighted)")
    axes[1].legend(frameon=False, fontsize=9, loc="upper left")
    fig.tight_layout(); fig.savefig(FIG / "fig_calibration.png", dpi=300); plt.close(fig)

    # Shape comparison: centred log-odds contribution of age and BMI in the three models
    lr = fitted["lr"].m
    names = list(X_lr(dev).columns)
    beta = dict(zip(names, lr.coef_[0]))
    ebm = fitted["ebm"].m
    shap = pd.read_csv(OUT / "stage1_xgb_shap_values_2017_2018.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for ax, var, k, lo, hi, xl in ((axes[0], "age", K_AGE, 20, 80, "Age (years)"),
                                   (axes[1], "bmi", K_BMI, 17, 50, "BMI (kg/m²)")):
        grid = np.linspace(lo, hi, 200)
        f_lr = beta[var] * grid + beta[f"{var}_nl"] * rcs3(grid, k)
        ref = np.average(beta[var] * dev[var] + beta[f"{var}_nl"] * rcs3(dev[var].to_numpy(), k), weights=dev["w"])
        ax.plot(grid, f_lr - ref, color=COL["lr"], lw=2, label=MODEL_LABEL["lr"])
        j = ebm.term_names_.index(var)
        edges = ebm.bins_[j][0]
        sc = ebm.term_scores_[j][1:-1]
        xs = np.concatenate([[lo], edges, [hi]])
        xs = np.clip(xs, lo, hi)
        ax.step(xs, np.concatenate([sc, [sc[-1]]]), where="post", color=COL["ebm"], lw=2, label="EBM (main effect)")
        s = shap[(shap[f"{var}_value"] >= lo) & (shap[f"{var}_value"] <= hi)]
        binned = s.groupby(np.round(s[f"{var}_value"]))[var].mean()
        ax.plot(binned.index, binned.values, color=COL["xgb"], lw=2, label="XGBoost (mean SHAP)")
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xlabel(xl); ax.set_xlim(lo, hi); _style(ax)
    axes[0].set_ylabel("Contribution to log-odds (centred)")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.tight_layout(); fig.savefig(FIG / "fig_shape_comparison.png", dpi=300); plt.close(fig)

    # Distribution of predicted risk with the top-20% cut-off (main model)
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, d, title in zip(axes, (dev, val), ("2017–2018", "2021–2023")):
        cut = wquantile(d["p_lr"], d["w"], 0.80)
        bins = np.linspace(0, 1, 41)
        ax.hist([d.loc[d.htn == 0, "p_lr"], d.loc[d.htn == 1, "p_lr"]], bins=bins,
                weights=[d.loc[d.htn == 0, "w"], d.loc[d.htn == 1, "w"]], stacked=True,
                color=[COL["lr"], "#eb6834"], edgecolor="white", linewidth=0.6,
                label=["Normotensive", "Hypertensive"])
        ax.axvline(cut, color=INK, lw=1.5, ls="--")
        ax.text(cut - 0.015, ax.get_ylim()[1] * 0.97, f"top-20% cut-off {cut:.2f}", fontsize=8.5, color=INK,
                ha="right", va="top", bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
        ax.set_title(title, fontsize=11, loc="left"); ax.set_xlabel("Predicted risk, logistic model"); _style(ax)
    axes[0].set_ylabel("Weighted count (normalised)")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.tight_layout(); fig.savefig(FIG / "fig_risk_distribution.png", dpi=300); plt.close(fig)


def figures_only():
    """Redraw the figures from saved predictions and models (python3 03_stage1_models.py --figures-only)."""
    dev, val = load("2017_2018"), load("2021_2023")
    pr = pd.read_csv(OUT / "stage1_predictions.csv")
    for d, cyc in ((dev, "2017_2018"), (val, "2021_2023")):
        d[["p_lr", "p_ebm", "p_xgb"]] = d[["SEQN"]].merge(pr[pr.cycle == cyc], on="SEQN", how="left")[["p_lr", "p_ebm", "p_xgb"]].to_numpy()
    saved = pickle.load(open(OUT / "stage1_models.pkl", "rb"))
    ebm = EBMModel(); ebm.m = saved["ebm"]
    make_figures(dev, val, {"lr": LRModel().fit(dev), "ebm": ebm})


if __name__ == "__main__":
    import sys
    figures_only() if "--figures-only" in sys.argv else main()
