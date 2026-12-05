"""
10_export_word.py
Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)

Assembles the paper tables (output/paper_tables, from 08) and figures
(../figures, from 09) into one Word file ready to paste
from: ../reports/Results_Tables_and_Figures.docx

Usage:  python3 10_export_word.py     (after 08 and 09; run from analysis/)
Needs:  python-docx
"""
from datetime import datetime
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

HERE = Path(__file__).resolve().parent
TAB = HERE / "output" / "paper_tables"
PKG = HERE.parent / "reports"
FIGS = HERE.parent / "figures"
OUTFILE = PKG / "Results_Tables_and_Figures.docx"
AUTHOR = "Sai Ram Reddy Solleti"
FONT = "Times New Roman"


def read(name):
    return pd.read_csv(TAB / name, dtype=str, keep_default_na=False)


sd = pd.read_csv(HERE / "output" / "stage2_sd_scaling.csv").set_index("variable")["sd_2017_2018"]
sizes = pd.read_csv(HERE / "output" / "stage2_group_sizes.csv")
smd = {r.cycle: r.analysis.split("= ")[1].split(";")[0] for r in sizes.itertuples() if "matching" in r.analysis}
knots = pd.read_csv(HERE / "output" / "stage1_lr_knots.csv")
k_age = ", ".join(f"{v:g}" for v in knots.query("variable == 'age'").value)
k_bmi = ", ".join(f"{v:g}" for v in knots.query("variable == 'bmi'").value)

# --------------------------------------------------------------------------- helpers
doc = Document()
st = doc.styles["Normal"]
st.font.name = FONT
st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)


def set_section(landscape):
    sec = doc.sections[-1]
    w, h = Inches(8.5), Inches(11)
    sec.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    sec.page_width, sec.page_height = (h, w) if landscape else (w, h)
    for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, side, Inches(0.8))


def new_section(landscape):
    doc.add_section()
    set_section(landscape)


def shade(cell, hex_fill):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), hex_fill)
    tcPr.append(shd)


def para(text, size=11, bold=False, italic=False, space_after=6, align=None, color=None):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.size = Pt(size); r.bold = bold; r.italic = italic
    if color:
        r.font.color.rgb = RGBColor.from_string(color)
    p.paragraph_format.space_after = Pt(space_after)
    if align:
        p.alignment = align
    return p


def caption(label, title):
    p = doc.add_paragraph()
    r1 = p.add_run(label + " "); r1.bold = True; r1.font.size = Pt(11)
    r2 = p.add_run(title); r2.font.size = Pt(11)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True


def note(text):
    para(text, size=8.5, space_after=14)


def table(df, size=8.5, first_col_width=None):
    t = doc.add_table(rows=1, cols=len(df.columns))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for j, col in enumerate(df.columns):
        c = t.rows[0].cells[j]
        c.text = ""
        r = c.paragraphs[0].add_run(str(col)); r.bold = True; r.font.size = Pt(size)
        shade(c, "E7E6E2")
    for _, row in df.iterrows():
        cells = t.add_row().cells
        heading = all(str(v) == "" for v in row.values[1:])
        for j, v in enumerate(row.values):
            txt = str(v)
            c = cells[j]; c.text = ""
            p = c.paragraphs[0]
            r = p.add_run(txt.lstrip() if j == 0 else txt)
            r.font.size = Pt(size)
            if j == 0 and txt.startswith("   "):
                p.paragraph_format.left_indent = Pt(8)
            if heading and j == 0:
                r.bold = True
            if j > 0 and (txt[:1].isdigit() or txt[:1] in "—<-"):
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    for row in t.rows:  # repeat header, compact cells
        for c in row.cells:
            for p in c.paragraphs:
                p.paragraph_format.space_after = Pt(0); p.paragraph_format.space_before = Pt(0)
    trPr = t.rows[0]._tr.get_or_add_trPr()
    hdr = OxmlElement("w:tblHeader"); hdr.set(qn("w:val"), "true"); trPr.append(hdr)
    if first_col_width:
        for row in t.rows:
            row.cells[0].width = Inches(first_col_width)
    return t


def figure(path, label, text, width):
    doc.add_picture(str(path), width=Inches(width))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = doc.add_paragraph()
    r1 = p.add_run(label + " "); r1.bold = True; r1.font.size = Pt(10)
    r2 = p.add_run(text); r2.font.size = Pt(10)
    p.paragraph_format.space_after = Pt(18)


# --------------------------------------------------------------------------- document
set_section(landscape=False)
para("Identifying Positive Deviance in Hypertension Risk", size=16, bold=True, space_after=2)
para("Results: tables and figures (NHANES 2017–2018 and August 2021–August 2023)", size=12, space_after=2)
para("TECH 646, Group 1: Joshua Nathaniel Burgos, Tristan Lorenz Norwood, Rishita Priya Penumaka "
     "and Sai Ram Reddy Solleti", size=10, italic=True, space_after=14)
para("Contents", size=12, bold=True, space_after=4)
for line in ["Table 1. Participant characteristics",
             "Table 2. Performance of the three expected-risk models",
             "Table 3. Odds ratios of being a positive deviant (main analysis)",
             "Table 4. Sensitivity analyses and replication",
             "Table 5. Results within income levels",
             "Table 6. Intake against dietary benchmarks",
             "Table 7. Exploratory nutrients (sodium, potassium, magnesium, calcium)",
             "Figures 1–6 and Supplementary Figures S1–S2",
             "Supplementary Tables S1–S7"]:
    para(line, size=10.5, space_after=1)
para("All estimates are survey-weighted with the two-day dietary weight (WTDR2D), masked variance strata and "
     "primary sampling units; n values are unweighted. Positive deviants are adults in the top 20% of predicted "
     "risk (survey-weighted 80th percentile of the main logistic model) who are normotensive; the comparison "
     "group is adults in the same top 20% who have hypertension (≥130/80 mmHg or current medication).",
     size=10, space_after=6)

# Table 1
new_section(landscape=True)
caption("Table 1.", "Characteristics of the analytic sample and of the high-risk group, by cycle")
table(read("table1_characteristics.csv"), size=8, first_col_width=2.6)
note("Values are survey-weighted means (SE) or percentages; n is unweighted. Positive deviants and comparison "
     "participants are adults in the top 20% of predicted risk from the logistic model who were normotensive or "
     "hypertensive, respectively. BMI, body mass index; BP, blood pressure; DASH, Dietary Approaches to Stop "
     "Hypertension; GED, General Educational Development; SE, standard error.")

# Table 2
caption("Table 2.", "Performance of the three expected-risk models in development (2017–2018) and temporal "
        "validation (August 2021–August 2023)")
table(read("table2_model_performance.csv"), size=8, first_col_width=1.6)
note("Development values are corrected for optimism by refitting each model in 200 bootstrap resamples. "
     "Validation values apply the 2017–2018 models unchanged, with 95% CIs from 500 design-based bootstrap "
     "replicates (primary sampling units resampled within strata). Ideal calibration: intercept 0, slope 1. "
     "Top 20%: survey-weighted observed hypertension prevalence and mean predicted risk among adults in the top "
     "20% of that model's predicted risk. AUROC, area under the receiver operating characteristic curve; EBM, "
     "Explainable Boosting Machine.")

# Table 3
caption("Table 3.", "Odds ratios (95% CI) of being a positive deviant, by diet and lifestyle factor")
table(read("table3_stage2_main.csv"), size=8.5, first_col_width=2.6)
note("Survey-weighted logistic regression within the top 20% of predicted risk (outcome: positive deviant vs "
     "comparison), adjusted for age and BMI (restricted cubic splines), sex, race/ethnicity, education and total "
     "energy intake (two-day mean, kcal/day; multivariable nutrient density model, Willett et al., 1997). "
     f"Continuous exposures are per standard deviation of the 2017–2018 analytic sample (sodium-to-potassium "
     f"ratio {sd['na_k_ratio']:.2f}; fibre {sd['fibre_per1000']:.1f} g/1,000 kcal; saturated fat "
     f"{sd['satfat_per1000']:.1f} g/1,000 kcal; DASH score {sd['dash_score']:.2f}). The DASH score was modelled "
     "separately because it shares nutrients with the mutually adjusted model. In 2017–2018, only 4 positive "
     "deviants were heavy drinkers, so alcohol was compared as any vs none. Confidence intervals use the design "
     "degrees of freedom (15 per cycle). — not applicable.")

# Table 4
caption("Table 4.", "Sensitivity analyses and replication: odds ratios (95% CI) of being a positive deviant")
table(read("table4_sensitivity.csv"), size=7.5, first_col_width=0.8)
note("Single-exposure models adjusted as in Table 3, except matching: 1:2 nearest-neighbour propensity-score "
     "matching on age, BMI, sex, race/ethnicity, education and the survey weight (caliper 0.2 SD of the logit), "
     "with balance checked on those variables and total energy intake (largest standardised mean difference "
     f"{smd.get('2017_2018', '')} in 2017–2018 and {smd.get('2021_2023', '')} in 2021–2023), analysed within "
     "matched sets with total energy intake as a covariate. For the 140/90 "
     "analysis the risk model and top 20% are unchanged and only the outcome is redefined. The final row applies "
     "the 2017–2018 risk cut-off directly to 2021–2023.")

# Table 5
caption("Table 5.", "Odds ratios (95% CI) of being a positive deviant within income levels")
table(read("table5_income.csv"), size=8, first_col_width=2.4)
note("PIR, poverty-income ratio (family income relative to the federal poverty level); participants with missing "
     "PIR (Table S5) are excluded. Models adjusted as in Table 3. Interaction p: design-based Wald test of "
     "income × exposure in the pooled model. — not estimable because a category had fewer than 5 participants; "
     "where heavy drinking was too sparse, alcohol was compared as any vs none. Results are exploratory given "
     "the small number of low-income positive deviants.")

# Table 6
caption("Table 6.", "Intake among positive deviants and comparison participants against dietary benchmarks")
table(read("table6_benchmarks.csv"), size=8.5, first_col_width=2.2)
note("Survey-weighted mean (SE) or percentage (SE) within the top 20% of predicted risk. Benchmarks: World Health "
     "Organization sodium and potassium guidelines (2012); fibre for blood-pressure control (Jama et al., 2024); "
     "DASH nutrient targets and accordance (Mellen et al., 2008).")

# Table 7
caption("Table 7.", "Exploratory nutrients: odds ratios (95% CI) of being a positive deviant per SD of nutrient "
        "density")
table(read("table7_exploratory_nutrients.csv"), size=8.5, first_col_width=2.6)
note("Exploratory analysis, reported separately because of the small number of positive deviants and the number "
     "of comparisons. Survey-weighted logistic regression within the top 20% of predicted risk, adjusted as in "
     "Table 3 (including total energy intake). Nutrients are two-day mean intakes per 1,000 kcal, per standard "
     "deviation of the 2017–2018 analytic sample (sodium "
     f"{sd['sodi_per1000']:.0f}, potassium {sd['pota_per1000']:.0f}, magnesium {sd['magn_per1000']:.0f} and "
     f"calcium {sd['calc_per1000']:.0f} mg/1,000 kcal). Single-nutrient models enter one nutrient at a time; the "
     "last two rows enter sodium and potassium density together, to show whether an association with the "
     "sodium-to-potassium ratio reflects lower sodium, higher potassium or both. Never told of high BP: "
     "comparison group restricted to hypertensive adults never told they had high blood pressure (sensitivity "
     "analysis S1).")

# Figures
new_section(landscape=False)
caps = [
    ("Figure1_study_design.png", "Figure 1.", "Study design. Expected risk is set from age, sex, race/ethnicity and "
     "BMI alone, so diet and lifestyle are compared only afterwards. The 2017–2018 models are applied unchanged to "
     "August 2021–August 2023.", 6.5),
    ("Figure2_participant_flow.png", "Figure 2.", "Participant flow from all NHANES participants to the analytic "
     "sample and the top 20% of predicted risk, by cycle.", 5.6),
    ("Figure3_calibration.png", "Figure 3.", "Calibration of the logistic regression, EBM and XGBoost models: "
     "survey-weighted observed hypertension against mean predicted risk by decile, in development (2017–2018) and "
     "temporal validation (2021–2023).", 6.8),
    ("Figure4_positive_deviance_odds_ratios.png", "Figure 4.", "Odds ratios (95% CI) of being a positive deviant for "
     "each diet and lifestyle factor, in the main analysis and with the comparison group restricted to adults "
     "never told they had high blood pressure.", 6.8),
    ("Figure5_dietary_benchmarks.png", "Figure 5.", "Mean intake as a percentage of each benchmark among positive "
     "deviants and comparison participants (95% CI).", 6.8),
    ("Figure6_model_shapes_age_bmi.png", "Figure 6.", "Contribution of age and BMI to the log-odds of hypertension "
     "in the three models: logistic regression spline, EBM shape function and mean XGBoost SHAP value "
     "(2017–2018).", 6.8),
    ("FigureS1_predicted_risk_distribution.png", "Figure S1.", "Survey-weighted distribution of predicted risk from "
     "the logistic model by hypertension status, with the top-20% cut-off.", 6.8),
    ("FigureS2_odds_ratios_by_income.png", "Figure S2.", "Odds ratios (95% CI) of being a positive deviant within "
     "income levels (exploratory).", 6.8),
]
for fname, label, text, width in caps:
    figure(FIGS / fname, label, text, width)

# Supplementary tables
new_section(landscape=False)
caption("Table S1.", "Participant flow and group sizes")
table(read("tableS1_flow.csv"), size=9, first_col_width=4.2)
note("The same criteria were applied in the same order to each cycle. PIR, poverty-income ratio.")

caption("Table S2.", "Stage 1 survey-weighted logistic regression (NHANES 2017–2018)")
table(read("tableS2_logistic_model.csv"), size=9, first_col_width=3.2)
note(f"Age and BMI were modelled with restricted cubic splines (knots at {k_age} years and {k_bmi} kg/m²), so "
     "their odds ratios are shown as contrasts. Race/ethnicity is interpreted as a marker of social and structural "
     "factors, not as a biological risk factor. p values use the design degrees of freedom.")

caption("Table S3.", "Agreement between the three expected-risk models")
table(read("tableS3a_model_groups.csv"), size=9, first_col_width=1.0)
para("", space_after=4)
table(read("tableS3b_model_agreement.csv"), size=9, first_col_width=1.0)
para("", space_after=4)
table(read("tableS3c_predictor_importance.csv"), size=9, first_col_width=1.6)
note("Jaccard index: participants flagged by both models divided by participants flagged by either. EBM term "
     "importance is the mean absolute contribution of each main-effect term; XGBoost importance is the "
     "survey-weighted mean absolute SHAP value (log-odds scale).")

new_section(landscape=True)
caption("Table S4.", "Dietary and lifestyle variables in the analytic samples")
table(read("tableS4_diet_descriptives.csv"), size=8, first_col_width=2.8)
note("Survey-weighted mean (SE) and median (5th–95th percentile). Nutrients are two-day means; densities are per "
     "1,000 kcal; DASH score as in Mellen et al. (2008). † Also analysed as exploratory exposures (Table 7). "
     "‡ Adjustment variable in all Stage 2 models, not compared as an exposure. MVPA, moderate-to-vigorous "
     "physical activity (moderate-equivalent minutes per week).")

caption("Table S5.", "Participants with missing poverty-income ratio")
table(read("tableS5_missing_income.csv"), size=8, first_col_width=0.9)
note("Unweighted % = number missing divided by the unweighted number of participants; weighted % = "
     "survey-weighted share (two-day dietary weight), which is the basis of the percentages in Table 1. Age, BMI "
     "and hypertension: survey-weighted mean (SE) or percentage (SE). Participants with missing PIR were kept in "
     "the overall analyses and excluded from the income-stratified analyses.")

caption("Table S6.", "Differences between the two NHANES cycles and how they were handled")
s6 = pd.DataFrame([
    ["Blood-pressure method", "Oscillometric (Omron HEM-907XL, three readings) plus auscultatory, in random order",
     "Oscillometric only, same device and protocol", "Oscillometric readings used in both cycles"],
    ["Medication question", "BPQ050A, asked if told to take medicine (BPQ040A)",
     "BPQ150, asked of all adults ever told they had high blood pressure", "Both coded as current medication (yes/no)"],
    ["Dietary recall mode", "Day 1 in person; day 2 by telephone", "Both days by telephone",
     "Same two-day mean and weight; difference noted"],
    ["Physical activity", "Work, transport and leisure items (PAQ605–PAD680)",
     "Leisure-time items only, frequency per day/week/month/year (PAD790–PAD820)",
     "Leisure-time activity used in both cycles; 41% vs 56% met 150 min/week, partly reflecting the change"],
    ["Sample design", "Oversampling by race/Hispanic origin and income", "Oversampling by age",
     "Cycle-specific weights; cycles analysed separately"],
    ["Alcohol, smoking, race/ethnicity", "ALQ111/121/130; SMQ020/040; RIDRETH3", "Same items", "No change needed"],
], columns=["Item", "2017–2018", "August 2021–August 2023", "Handling"])
table(s6, size=8.5, first_col_width=1.6)
note("Sources: NHANES data documentation for each file (National Center for Health Statistics).")

caption("Table S7.", "Performance of the main logistic model within subgroups")
table(read("tableS7_subgroup_performance.csv"), size=8, first_col_width=1.6)
note("2017–2018 values are apparent performance in the development data; 2021–2023 values are temporal validation "
     "of the unchanged model. n and number with hypertension are unweighted; percentages, AUROC and calibration "
     "slopes are survey-weighted, with design-based 95% CIs for the slope (logistic recalibration of the outcome on "
     "the model's linear predictor within each subgroup). Hispanic combines Mexican American and Other Hispanic. "
     "AUROC is lower within age groups because age, the strongest predictor, varies less within them. "
     "PIR, poverty-income ratio.")

# --------------------------------------------------------------------------- metadata
cp = doc.core_properties
cp.author = AUTHOR
cp.last_modified_by = AUTHOR
cp.title = "Identifying Positive Deviance in Hypertension Risk: results tables and figures"
cp.subject = "TECH 646, Group 1"
cp.comments = ""
cp.keywords = "NHANES; hypertension; positive deviance; EBM; XGBoost"
cp.category = ""
cp.revision = 1
cp.created = cp.modified = datetime.now()
PKG.mkdir(parents=True, exist_ok=True)
doc.save(OUTFILE)
print("Saved", OUTFILE)
