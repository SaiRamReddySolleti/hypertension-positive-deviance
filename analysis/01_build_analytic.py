"""
01_build_analytic.py
Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)

Builds the analytic data set for each NHANES cycle exactly as specified in the
final methodology (Sections 2.2-2.6), including the dietary specifications set
by the study nutritionist:

  * 2017-2018 (development) and August 2021-August 2023 (temporal validation)
  * Outcome from the oscillometric files (BPXO_J / BPXO_L), 2017 ACC/AHA 130/80
    or current medication (BPQ050A in 2017-18, BPQ150 in 2021-23); 140/90 kept
    for the sensitivity analysis
  * Diet = mean of DR1TOT + DR2TOT, both recalls reliable, sex-specific energy
    limits, Na:K molar ratio, fibre and saturated fat per 1,000 kcal, nutrient-
    based DASH score (Mellen et al., 2008)
  * Alcohol (ALQ), leisure-time MVPA (PAQ), smoking (SMQ), education, PIR

Every DEMO participant is written out (with flags), not only the analytic
sample, so that the survey design can be built on the full file and the
analytic sample handled as a domain (Section 2.3).

Usage:  python3 01_build_analytic.py            (run from analysis/)
Input:  ../data/NHANES_2017_2018/xpt/*.xpt, ../data/NHANES_2021_2023/xpt/*.xpt
Output: output/analytic_2017_2018.csv, output/analytic_2021_2023.csv,
        output/flow_counts.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadstat
import warnings

warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)

CYCLES = {
    "2017_2018": {"suffix": "J", "folder": ROOT / "data" / "NHANES_2017_2018" / "xpt"},
    "2021_2023": {"suffix": "L", "folder": ROOT / "data" / "NHANES_2021_2023" / "xpt"},
}

NUTRIENTS = {  # short name -> NHANES stem (DR1T___ / DR2T___)
    "kcal": "KCAL", "prot": "PROT", "tfat": "TFAT", "sfat": "SFAT",
    "chol": "CHOL", "fibe": "FIBE", "magn": "MAGN", "calc": "CALC",
    "sodi": "SODI", "pota": "POTA",
}

RACE = {1: "Mexican American", 2: "Other Hispanic", 3: "NH White",
        4: "NH Black", 6: "NH Asian", 7: "Other/multiracial"}
EDUC = {1: "Less than HS", 2: "Less than HS", 3: "HS/GED",
        4: "Some college/AA", 5: "College graduate+"}

# ALQ121: past-12-month drinking frequency -> drinking days per week
ALQ121_DAYS_PER_WEEK = {
    1: 7.0,            # every day
    2: 5.5,            # nearly every day
    3: 3.5,            # 3-4 times a week
    4: 2.0,            # 2 times a week
    5: 1.0,            # once a week
    6: 2.5 * 12 / 52,  # 2-3 times a month
    7: 1.0 * 12 / 52,  # once a month
    8: 9.0 / 52,       # 7-11 times in the last year
    9: 4.5 / 52,       # 3-6 times in the last year
    10: 1.5 / 52,      # 1-2 times in the last year
}

# Mellen et al. (2008) nutrient-based DASH score: (target = 1, intermediate = 0.5)
# '%E' = percent of energy, '/1000' = per 1,000 kcal; direction: 'le' or 'ge'
DASH_TARGETS = {
    "sfat_pctE": ("le", 6.0, 11.0),
    "tfat_pctE": ("le", 27.0, 32.0),
    "prot_pctE": ("ge", 18.0, 16.5),
    "chol_per1000": ("le", 71.4, 107.1),
    "fibe_per1000": ("ge", 14.8, 9.5),
    "magn_per1000": ("ge", 238.0, 158.0),
    "calc_per1000": ("ge", 590.0, 402.0),
    "pota_per1000": ("ge", 2238.0, 1534.0),
    "sodi_per1000": ("le", 1143.0, 1286.0),
}


def read(folder, name):
    df, _ = pyreadstat.read_xport(str(folder / f"{name}.xpt"), encoding="latin1")
    # SAS transport artefact: true zeros can come back as ~5e-79
    num = df.select_dtypes("number").columns
    df[num] = df[num].mask(df[num].abs() < 1e-10, 0.0)
    return df


def code_medication(bpq, suffix):
    """Current prescribed BP medication: 1 yes, 0 no, NaN unknown (Section 2.4)."""
    med = pd.Series(np.nan, index=bpq.index)
    told = bpq["BPQ020"]
    med[told == 2] = 0                       # never told high BP -> not on medication
    if suffix == "J":
        told_take = bpq["BPQ040A"]
        now = bpq["BPQ050A"]
        med[(told == 1) & (told_take == 2)] = 0   # never told to take medicine
        med[(told == 1) & (told_take == 1) & (now == 2)] = 0
        med[(told == 1) & (told_take == 1) & (now == 1)] = 1
    else:
        now = bpq["BPQ150"]
        med[(told == 1) & (now == 2)] = 0
        med[(told == 1) & (now == 1)] = 1
    return med


def alcohol(df):
    """Usual drinks per week and non-drinker / moderate / heavy (Dietary Guidelines limits)."""
    a111, a121, a130 = df["ALQ111"], df["ALQ121"], df["ALQ130"]
    drinks = pd.Series(np.nan, index=df.index)
    none = (a111 == 2) | (a121 == 0)
    drinks[none] = 0.0
    ok = (a111 == 1) & a121.isin(ALQ121_DAYS_PER_WEEK) & a130.between(1, 15)
    drinks[ok] = a121[ok].map(ALQ121_DAYS_PER_WEEK) * a130[ok]   # 15 = "15 or more"
    limit = np.where(df["female"] == 1, 7.0, 14.0)
    cat = pd.Series(pd.NA, index=df.index, dtype="object")
    cat[drinks == 0] = "Non-drinker"
    cat[(drinks > 0) & (drinks <= limit)] = "Moderate"
    cat[drinks > limit] = "Heavy"
    return drinks, cat


def pa_2017(df):
    """Leisure-time MVPA, 2017-2018 (PAQ650-PAD675), moderate-equivalent min/week."""
    def part(flag, days, mins):
        out = pd.Series(np.nan, index=df.index)
        out[df[flag] == 2] = 0.0
        ok = (df[flag] == 1) & df[days].between(1, 7) & df[mins].between(1, 7776)
        out[ok] = df.loc[ok, days] * df.loc[ok, mins]
        return out
    vig = part("PAQ650", "PAQ655", "PAD660")
    mod = part("PAQ665", "PAQ670", "PAD675")
    return mod, vig


def pa_2021(df):
    """Leisure-time MVPA, 2021-2023 (PAD790Q-PAD820), moderate-equivalent min/week."""
    per_week = {"D": 7.0, "W": 1.0, "M": 12.0 / 52.0, "Y": 1.0 / 52.0}

    def part(freq, unit, mins):
        out = pd.Series(np.nan, index=df.index)
        out[df[freq] == 0] = 0.0
        ok = (df[freq].between(1, 7776) & df[unit].isin(per_week)
              & df[mins].between(1, 7776))
        out[ok] = df.loc[ok, freq] * df.loc[ok, unit].map(per_week) * df.loc[ok, mins]
        return out
    mod = part("PAD790Q", "PAD790U", "PAD800")
    vig = part("PAD810Q", "PAD810U", "PAD820")
    return mod, vig


def smoking(df):
    s = pd.Series(pd.NA, index=df.index, dtype="object")
    s[df["SMQ020"] == 2] = "Never"
    s[(df["SMQ020"] == 1) & df["SMQ040"].isin([1, 2])] = "Current"
    s[(df["SMQ020"] == 1) & (df["SMQ040"] == 3)] = "Former"
    return s


def dash_score(df):
    total = pd.Series(0.0, index=df.index)
    for comp, (direction, target, inter) in DASH_TARGETS.items():
        x = df[comp]
        if direction == "le":
            pts = np.where(x <= target, 1.0, np.where(x <= inter, 0.5, 0.0))
        else:
            pts = np.where(x >= target, 1.0, np.where(x >= inter, 0.5, 0.0))
        df[f"dash_{comp}"] = np.where(x.isna(), np.nan, pts)
        total = total + df[f"dash_{comp}"]
    return total


def build(cycle, cfg):
    sfx, folder = cfg["suffix"], cfg["folder"]
    demo = read(folder, f"DEMO_{sfx}")
    bpxo = read(folder, f"BPXO_{sfx}")
    bpq = read(folder, f"BPQ_{sfx}")
    bmx = read(folder, f"BMX_{sfx}")
    dr1 = read(folder, f"DR1TOT_{sfx}")
    dr2 = read(folder, f"DR2TOT_{sfx}")
    alq = read(folder, f"ALQ_{sfx}")
    paq = read(folder, f"PAQ_{sfx}")
    smq = read(folder, f"SMQ_{sfx}")

    bpq = bpq.assign(med=code_medication(bpq, sfx))
    d1 = dr1[["SEQN", "WTDR2D", "DR1DRSTZ"] + [f"DR1T{v}" for v in NUTRIENTS.values()]]
    d2 = dr2[["SEQN", "DR2DRSTZ"] + [f"DR2T{v}" for v in NUTRIENTS.values()]]

    df = (demo[["SEQN", "RIDSTATR", "RIAGENDR", "RIDAGEYR", "RIDRETH3", "DMDEDUC2",
                "RIDEXPRG", "INDFMPIR", "WTMEC2YR", "SDMVSTRA", "SDMVPSU"]]
          .merge(bpxo[["SEQN"] + [f"BPXOSY{i}" for i in (1, 2, 3)] + [f"BPXODI{i}" for i in (1, 2, 3)]], on="SEQN", how="left")
          .merge(bpq[["SEQN", "BPQ020", "med"]], on="SEQN", how="left")
          .merge(bmx[["SEQN", "BMXBMI"]], on="SEQN", how="left")
          .merge(d1, on="SEQN", how="left").merge(d2, on="SEQN", how="left")
          .merge(alq[["SEQN", "ALQ111", "ALQ121", "ALQ130"]], on="SEQN", how="left")
          .merge(paq[["SEQN"] + (["PAQ650", "PAQ655", "PAD660", "PAQ665", "PAQ670", "PAD675"] if sfx == "J"
                                 else ["PAD790Q", "PAD790U", "PAD800", "PAD810Q", "PAD810U", "PAD820"])],
                 on="SEQN", how="left")
          .merge(smq[["SEQN", "SMQ020", "SMQ040"]], on="SEQN", how="left"))
    df.insert(0, "cycle", cycle)

    # ---- predictors and adjustment variables
    df["age"] = df["RIDAGEYR"]                       # top-coded at 80 by NCHS
    df["female"] = (df["RIAGENDR"] == 2).astype(int)
    df["race"] = df["RIDRETH3"].map(RACE)
    df["bmi"] = df["BMXBMI"]
    df["educ"] = df["DMDEDUC2"].map(EDUC)
    df["pir"] = df["INDFMPIR"]
    df["income"] = np.select([df["pir"] < 1.3, df["pir"] >= 1.3], ["PIR<1.3", "PIR>=1.3"], "Missing")

    # ---- outcome (oscillometric, mean of valid readings, up to 3)
    sy = df[[f"BPXOSY{i}" for i in (1, 2, 3)]].where(lambda x: x > 0)
    di = df[[f"BPXODI{i}" for i in (1, 2, 3)]].where(lambda x: x > 0)
    df["sbp"], df["dbp"] = sy.mean(axis=1), di.mean(axis=1)
    df["n_bp_readings"] = sy.notna().sum(axis=1)
    has_bp = df["sbp"].notna() & df["dbp"].notna()
    known = has_bp & df["med"].notna()
    df["htn"] = np.where(known, ((df["sbp"] >= 130) | (df["dbp"] >= 80) | (df["med"] == 1)).astype(float), np.nan)
    df["htn140"] = np.where(known, ((df["sbp"] >= 140) | (df["dbp"] >= 90) | (df["med"] == 1)).astype(float), np.nan)
    df["ever_told_hbp"] = df["BPQ020"].map({1: 1.0, 2: 0.0})

    # ---- diet: two-day means (Section 2.6)
    for short, stem in NUTRIENTS.items():
        df[short] = (df[f"DR1T{stem}"] + df[f"DR2T{stem}"]) / 2.0
    E = df["kcal"]
    df["sodium_mg"], df["potassium_mg"] = df["sodi"], df["pota"]
    df["na_k_ratio"] = (df["sodi"] / 22.99) / (df["pota"] / 39.10)
    df["fibre_per1000"] = df["fibe"] / E * 1000
    df["satfat_per1000"] = df["sfat"] / E * 1000
    df["sfat_pctE"] = df["sfat"] * 9 / E * 100
    df["tfat_pctE"] = df["tfat"] * 9 / E * 100
    df["prot_pctE"] = df["prot"] * 4 / E * 100
    for n in ("chol", "fibe", "magn", "calc", "pota", "sodi"):
        df[f"{n}_per1000"] = df[n] / E * 1000
    df["dash_score"] = dash_score(df)
    df["dash_accordant"] = np.where(df["dash_score"].isna(), np.nan, (df["dash_score"] >= 4.5).astype(float))

    # ---- lifestyle
    df["drinks_per_week"], df["alcohol"] = alcohol(df)
    mod, vig = (pa_2017 if sfx == "J" else pa_2021)(df)
    df["mvpa_min_wk"] = mod + 2 * vig
    df["pa_meets"] = np.where(df["mvpa_min_wk"].isna(), np.nan, (df["mvpa_min_wk"] >= 150).astype(float))
    df["smoking"] = smoking(df)

    # ---- survey design variables (two-day dietary weight is the analysis weight)
    df["WTDR2D"] = df["WTDR2D"].fillna(0.0)

    # ---- exclusion steps, applied in order (Section 2.3)
    energy_ok = np.where(df["female"] == 1, df["kcal"].between(500, 3500), df["kcal"].between(800, 4200))
    steps = [
        ("All participants in DEMO", pd.Series(True, index=df.index)),
        ("1. Aged 20 years or older", df["age"] >= 20),
        ("2. Interviewed and MEC-examined", df["RIDSTATR"] == 2),
        ("3. Not pregnant", df["RIDEXPRG"] != 1),
        ("4. Valid oscillometric BP and known medication status", known),
        ("5. Reliable recalls on both days", (df["DR1DRSTZ"] == 1) & (df["DR2DRSTZ"] == 1)),
        ("6. Plausible two-day mean energy intake", pd.Series(energy_ok, index=df.index)),
        ("7. BMI available", df["bmi"].notna()),
        ("8. Education, alcohol, physical activity and smoking available",
         df["educ"].notna() & df["alcohol"].notna() & df["mvpa_min_wk"].notna() & df["smoking"].notna()),
    ]
    keep = pd.Series(True, index=df.index)
    flow = []
    for i, (label, cond) in enumerate(steps):
        keep &= cond.fillna(False).astype(bool)
        df[f"step{i}"] = keep.astype(int)
        flow.append({"cycle": cycle, "step": i, "criterion": label, "n_remaining": int(keep.sum())})
    df["in_analysis"] = keep.astype(int)
    assert (df.loc[keep, "WTDR2D"] > 0).all(), "analytic participant with zero two-day weight"

    cols = (["cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTDR2D", "WTMEC2YR", "in_analysis"]
            + [f"step{i}" for i in range(len(steps))]
            + ["age", "female", "race", "bmi", "educ", "pir", "income",
               "sbp", "dbp", "n_bp_readings", "med", "htn", "htn140", "ever_told_hbp",
               "kcal", "sodium_mg", "potassium_mg", "na_k_ratio", "fibre_per1000", "satfat_per1000",
               "sfat_pctE", "tfat_pctE", "prot_pctE", "chol_per1000", "fibe_per1000", "magn_per1000",
               "calc_per1000", "pota_per1000", "sodi_per1000", "dash_score", "dash_accordant"]
            + [f"dash_{c}" for c in DASH_TARGETS]
            + ["drinks_per_week", "alcohol", "mvpa_min_wk", "pa_meets", "smoking"])
    df[cols].to_csv(OUT / f"analytic_{cycle}.csv", index=False)
    return pd.DataFrame(flow)


if __name__ == "__main__":
    flows = [build(c, cfg) for c, cfg in CYCLES.items()]
    flow = pd.concat(flows)
    flow.to_csv(OUT / "flow_counts.csv", index=False)
    print(flow.pivot(index=["step", "criterion"], columns="cycle", values="n_remaining").to_string())
