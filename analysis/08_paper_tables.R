# 08_paper_tables.R
# Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)
#
# Builds the publication tables (formatted text, ready for the paper) from the
# outputs of scripts 01-06, plus Table 1 (survey-weighted participant
# characteristics), which is computed here.
#
#   Table 1  Characteristics: analytic sample, positive deviants, comparison group
#   Table 2  Stage 1 model performance (development and temporal validation)
#   Table 3  Stage 2: odds ratios of being a positive deviant (main analysis)
#   Table 4  Sensitivity analyses and replication
#   Table 5  Income-stratified results and income x exposure tests
#   Table 6  Intake against dietary benchmarks
#   Table 7  Exploratory nutrients: sodium, potassium, magnesium, calcium per 1,000 kcal (Nov 2026)
#   Table S1 Participant flow          Table S2 Stage 1 logistic model
#   Table S3 Agreement between the three risk models
#   Table S4 Dietary and lifestyle variables (Checkpoint 2)
#   Table S5 Participants with missing income data
#   Table S7 Main logistic model within subgroups (sex, age, race/ethnicity, income)
#            (Table S6, the cross-cycle differences, is written directly in 10_export_word.py)
#
# Usage:  Rscript 08_paper_tables.R      (after 01-06; run from analysis/)
# Output: output/paper_tables/*.csv

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")
# tables contain non-ASCII symbols (en dashes, >=, superscript 2): make sure R writes them as UTF-8
if (!l10n_info()$`UTF-8`) for (loc in c("en_US.UTF-8", "C.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
out <- file.path("output", "paper_tables")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.csv(file.path("output", f), stringsAsFactors = FALSE, check.names = FALSE)
cycles <- c("2017_2018", "2021_2023")
cyc_lab <- c("2017_2018" = "2017–2018", "2021_2023" = "2021–2023")

f1 <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = ",")
fn <- function(x) formatC(x, format = "d", big.mark = ",")
or_ci <- function(or, lo, hi) ifelse(is.na(or), "—", sprintf("%.2f (%.2f–%.2f)", or, lo, hi))
pfmt <- function(p) ifelse(is.na(p), "—", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
save <- function(df, name) write.csv(df, file.path(out, name), row.names = FALSE, fileEncoding = "UTF-8")

# ------------------------------------------------------------------ Table 1
preds <- rd("stage1_predictions.csv")
t1_rows <- list(); t1_n <- list()
for (cyc in cycles) {
  d <- rd(sprintf("analytic_%s.csv", cyc))
  d <- merge(d, preds[preds$cycle == cyc, c("SEQN", "top20_lr")], by = "SEQN", all.x = TRUE)
  d <- d[d$WTDR2D > 0, ]
  d$grp <- ifelse(d$in_analysis == 1 & d$top20_lr %in% 1 & d$htn == 0, "pd",
                  ifelse(d$in_analysis == 1 & d$top20_lr %in% 1 & d$htn == 1, "cmp", "other"))
  d$race <- factor(d$race, levels = c("NH White", "NH Black", "Mexican American", "Other Hispanic", "NH Asian", "Other/multiracial"))
  d$educ <- factor(d$educ, levels = c("Less than HS", "HS/GED", "Some college/AA", "College graduate+"))
  d$income <- factor(d$income, levels = c("PIR<1.3", "PIR>=1.3", "Missing"))
  d$alcohol <- factor(d$alcohol, levels = c("Non-drinker", "Moderate", "Heavy"))
  d$smoking <- factor(d$smoking, levels = c("Never", "Former", "Current"))
  base <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D, nest = TRUE, data = d)
  groups <- list(all = subset(base, in_analysis == 1), pd = subset(base, grp == "pd"), cmp = subset(base, grp == "cmp"))
  t1_n[[cyc]] <- sapply(c(all = "all", pd = "pd", cmp = "cmp"), function(g)
    if (g == "all") sum(d$in_analysis == 1) else sum(d$grp == g))
  mean_row <- function(v, label, dig = 1) {
    vals <- sapply(groups, function(des) { m <- svymean(as.formula(paste0("~", v)), des, na.rm = TRUE)
      sprintf("%s (%s)", f1(coef(m)[1], dig), f1(SE(m)[1], dig)) })
    data.frame(variable = label, cycle = cyc, all = vals[["all"]], pd = vals[["pd"]], cmp = vals[["cmp"]])
  }
  pct_rows <- function(v, header) {
    est <- lapply(groups, function(des) coef(svymean(as.formula(paste0("~", v)), des, na.rm = TRUE)))
    levs <- levels(d[[v]])
    rbind(data.frame(variable = header, cycle = cyc, all = "", pd = "", cmp = ""),
          do.call(rbind, lapply(levs, function(l) {
            k <- paste0(v, l)
            data.frame(variable = paste0("   ", l), cycle = cyc,
                       all = f1(100 * est$all[k]), pd = f1(100 * est$pd[k]), cmp = f1(100 * est$cmp[k]))
          })))
  }
  bin_row <- function(v, label) {
    vals <- sapply(groups, function(des) unname(f1(100 * coef(svymean(as.formula(paste0("~", v)), des, na.rm = TRUE))[1])))
    data.frame(variable = label, cycle = cyc, all = vals[["all"]], pd = vals[["pd"]], cmp = vals[["cmp"]])
  }
  t1_rows[[cyc]] <- rbind(
    data.frame(variable = "Demographics and body size", cycle = cyc, all = "", pd = "", cmp = ""),
    mean_row("age", "Age, years, mean (SE)"),
    bin_row("female", "Female, %"),
    pct_rows("race", "Race/ethnicity, %"),
    mean_row("bmi", "BMI, kg/m², mean (SE)"),
    pct_rows("educ", "Education, %"),
    pct_rows("income", "Poverty-income ratio, %"),
    data.frame(variable = "Blood pressure", cycle = cyc, all = "", pd = "", cmp = ""),
    mean_row("sbp", "Systolic BP, mmHg, mean (SE)"),
    mean_row("dbp", "Diastolic BP, mmHg, mean (SE)"),
    bin_row("htn", "Hypertension (≥130/80 mmHg or medication), %"),
    bin_row("med", "Taking BP medication, %"),
    bin_row("ever_told_hbp", "Ever told of high BP, %"),
    data.frame(variable = "Diet (two-day mean)", cycle = cyc, all = "", pd = "", cmp = ""),
    mean_row("na_k_ratio", "Sodium-to-potassium ratio (molar), mean (SE)", 2),
    mean_row("sodium_mg", "Sodium, mg/day, mean (SE)", 0),
    mean_row("potassium_mg", "Potassium, mg/day, mean (SE)", 0),
    mean_row("fibre_per1000", "Fibre, g/1,000 kcal, mean (SE)"),
    mean_row("satfat_per1000", "Saturated fat, g/1,000 kcal, mean (SE)"),
    mean_row("dash_score", "DASH score (0–9), mean (SE)", 2),
    bin_row("dash_accordant", "DASH accordant (score ≥4.5), %"),
    data.frame(variable = "Lifestyle", cycle = cyc, all = "", pd = "", cmp = ""),
    pct_rows("alcohol", "Alcohol, %"),
    bin_row("pa_meets", "Leisure-time activity ≥150 min/week, %"),
    pct_rows("smoking", "Smoking, %"))
}
lab_fix <- c("NH White" = "Non-Hispanic White", "NH Black" = "Non-Hispanic Black", "NH Asian" = "Non-Hispanic Asian",
             "Other/multiracial" = "Other or multiracial", "Less than HS" = "Less than high school",
             "HS/GED" = "High school or GED", "Some college/AA" = "Some college or associate degree",
             "College graduate+" = "College graduate or above", "PIR<1.3" = "Below 1.3", "PIR>=1.3" = "1.3 or above",
             "Missing" = "Missing", "Non-drinker" = "None", "Moderate" = "Moderate (≤7/week women, ≤14 men)",
             "Heavy" = "Heavy")
t1 <- data.frame(Characteristic = t1_rows[["2017_2018"]]$variable,
                 t1_rows[["2017_2018"]][, c("all", "pd", "cmp")], t1_rows[["2021_2023"]][, c("all", "pd", "cmp")],
                 check.names = FALSE)
names(t1) <- c("Characteristic",
               sprintf("2017–2018 analytic sample (n = %s)", fn(t1_n[["2017_2018"]][["all"]])),
               sprintf("2017–2018 positive deviants (n = %s)", fn(t1_n[["2017_2018"]][["pd"]])),
               sprintf("2017–2018 comparison (n = %s)", fn(t1_n[["2017_2018"]][["cmp"]])),
               sprintf("2021–2023 analytic sample (n = %s)", fn(t1_n[["2021_2023"]][["all"]])),
               sprintf("2021–2023 positive deviants (n = %s)", fn(t1_n[["2021_2023"]][["pd"]])),
               sprintf("2021–2023 comparison (n = %s)", fn(t1_n[["2021_2023"]][["cmp"]])))
for (k in names(lab_fix)) t1$Characteristic <- sub(paste0("^   ", gsub("([+()])", "\\\\\\1", k), "$"),
                                                    paste0("   ", lab_fix[[k]]), t1$Characteristic)
save(t1, "table1_characteristics.csv")

# ------------------------------------------------------------------ Table 2
perf <- rd("stage1_performance.csv")
cal20 <- rd("stage1_top20_calibration.csv")
models <- c("Logistic regression (main)", "EBM", "XGBoost")
g <- function(m, met, col) perf[perf$model == m & perf$metric == met, col]
t2 <- do.call(rbind, lapply(models, function(m) {
  c20 <- function(cy) { r <- cal20[cal20$model == m & cal20$cycle == cy, ]
    sprintf("%.2f / %.2f", r$observed_htn_top20, r$mean_predicted_top20) }
  data.frame(
    Model = sub(" \\(main\\)", " (main model)", m),
    `2017–2018 AUROC` = sprintf("%.3f", g(m, "auroc", "dev_corrected")),
    `2017–2018 Brier score` = sprintf("%.3f", g(m, "brier", "dev_corrected")),
    `2017–2018 calibration slope` = sprintf("%.2f", g(m, "cal_slope", "dev_corrected")),
    `2017–2018 top 20%: observed / predicted` = c20("2017_2018"),
    `2021–2023 AUROC (95% CI)` = sprintf("%.3f (%.3f–%.3f)", g(m, "auroc", "val_2021_2023"), g(m, "auroc", "val_ci_low"), g(m, "auroc", "val_ci_high")),
    `2021–2023 Brier score (95% CI)` = sprintf("%.3f (%.3f–%.3f)", g(m, "brier", "val_2021_2023"), g(m, "brier", "val_ci_low"), g(m, "brier", "val_ci_high")),
    `2021–2023 calibration intercept (95% CI)` = sprintf("%.2f (%.2f to %.2f)", g(m, "cal_intercept", "val_2021_2023"), g(m, "cal_intercept", "val_ci_low"), g(m, "cal_intercept", "val_ci_high")),
    `2021–2023 calibration slope (95% CI)` = sprintf("%.2f (%.2f–%.2f)", g(m, "cal_slope", "val_2021_2023"), g(m, "cal_slope", "val_ci_low"), g(m, "cal_slope", "val_ci_high")),
    `2021–2023 top 20%: observed / predicted` = c20("2021_2023"),
    check.names = FALSE)
}))
save(t2, "table2_model_performance.csv")

# ------------------------------------------------------------------ Table 3
res <- rd("stage2_results.csv")
terms <- c(na_k_ratio_z = "Sodium-to-potassium ratio, per SD", fibre_per1000_z = "Fibre, g/1,000 kcal, per SD",
           satfat_per1000_z = "Saturated fat, g/1,000 kcal, per SD", dash_score_z = "DASH score, per SD",
           alcohol2Drinker = "Any alcohol vs none", alcoholModerate = "Moderate drinking vs none",
           alcoholHeavy = "Heavy drinking vs none", `pa_meetsMeets 150 min/wk` = "Leisure-time activity ≥150 min/week",
           smokingFormer = "Former vs never smoker", smokingCurrent = "Current vs never smoker")
get_or <- function(cyc, an, inc, mdl, term) {
  r <- res[res$cycle == cyc & res$analysis == an & res$income == inc & res$model == mdl & res$term == term, ]
  if (nrow(r) == 0) return("—")
  if (term == "dash_score_z" && mdl == "mutually adjusted") return("—")
  or_ci(r$OR[1], r$lower[1], r$upper[1])
}
n_lab <- function(cyc, an, inc = "All") { r <- res[res$cycle == cyc & res$analysis == an & res$income == inc, ][1, ]
  sprintf("%s / %s", fn(r$n_pd), fn(r$n_comparison)) }
t3 <- data.frame(Exposure = c("Positive deviants / comparison, n", unname(terms)), check.names = FALSE)
for (cyc in cycles) for (mdl in c("single exposure", "mutually adjusted")) {
  col <- sprintf("%s %s", cyc_lab[[cyc]], ifelse(mdl == "single exposure", "single-exposure model", "mutually adjusted model"))
  t3[[col]] <- c(n_lab(cyc, "main"), sapply(names(terms), function(tm) get_or(cyc, "main", "All", mdl, tm)))
}
keep <- apply(t3[-1, -1], 1, function(x) any(x != "—"))
t3 <- t3[c(TRUE, keep), ]
save(t3, "table3_stage2_main.csv")

# ------------------------------------------------------------------ Table 4
sens <- c("main" = "Main analysis", "sensitivity: unaware comparison group" = "Comparison group never told of high BP",
          "sensitivity: 1:2 matching" = "1:2 propensity-score matching", "sensitivity: 140/90 threshold" = "Hypertension at 140/90 mmHg",
          "sensitivity: EBM top 20%" = "Top 20% set by EBM", "sensitivity: XGBoost top 20%" = "Top 20% set by XGBoost",
          "sensitivity: top 10%" = "Top 10% of predicted risk", "sensitivity: top 25%" = "Top 25% of predicted risk",
          "replication check: 2017-2018 cut-off" = "2017–2018 risk cut-off applied")
sens_terms <- c("na_k_ratio_z", "fibre_per1000_z", "satfat_per1000_z", "dash_score_z", "pa_meetsMeets 150 min/wk", "smokingCurrent")
t4 <- do.call(rbind, lapply(cycles, function(cyc) do.call(rbind, lapply(names(sens), function(an) {
  if (!any(res$cycle == cyc & res$analysis == an)) return(NULL)
  mdl <- if (grepl("matching", an)) res$model[res$cycle == cyc & res$analysis == an][1] else "single exposure"
  row <- data.frame(Cycle = cyc_lab[[cyc]], Analysis = sens[[an]], `Positive deviants / comparison` = n_lab(cyc, an), check.names = FALSE)
  for (tm in sens_terms) row[[terms[[tm]]]] <- get_or(cyc, an, "All", mdl, tm)
  row
}))))
save(t4, "table4_sensitivity.csv")

# ------------------------------------------------------------------ Table 5
inter <- rd("stage2_income_interaction_tests.csv")
emap <- c(na_k = "na_k_ratio_z", fibre = "fibre_per1000_z", satfat = "satfat_per1000_z", dash = "dash_score_z",
          alcohol = "alcohol", pa = "pa_meets", smoking = "smoking")
t5 <- data.frame(Exposure = c("Positive deviants / comparison, n", unname(terms)), check.names = FALSE)
for (cyc in cycles) {
  for (inc in c("PIR<1.3", "PIR>=1.3")) {
    col <- sprintf("%s PIR %s", cyc_lab[[cyc]], ifelse(inc == "PIR<1.3", "below 1.3", "1.3 or above"))
    t5[[col]] <- c(n_lab(cyc, "income-stratified", inc),
                   sapply(names(terms), function(tm) get_or(cyc, "income-stratified", inc, "single exposure", tm)))
  }
  pcol <- sprintf("%s interaction p", cyc_lab[[cyc]])
  t5[[pcol]] <- c("", sapply(names(terms), function(tm) {
    e <- names(emap)[sapply(emap, function(v) startsWith(tm, v))][1]
    r <- inter[inter$cycle == cyc & inter$exposure == e, ]
    if (nrow(r) == 0) return("") ; pfmt(r$wald_p[1])
  }))
}
keep <- apply(t5[-1, grep("PIR", names(t5))], 1, function(x) any(x != "—"))
t5 <- t5[c(TRUE, keep), ]
# report each interaction p only once per exposure (first row of that exposure)
for (cyc in cycles) {
  pcol <- sprintf("%s interaction p", cyc_lab[[cyc]]); seen <- character()
  for (i in seq_len(nrow(t5))[-1]) {
    tm <- names(terms)[match(t5$Exposure[i], terms)]
    e <- names(emap)[sapply(emap, function(v) startsWith(tm, v))][1]
    if (e %in% seen) t5[[pcol]][i] <- "" else seen <- c(seen, e)
  }
}
save(t5, "table5_income.csv")

# ------------------------------------------------------------------ Table 6
b <- rd("stage2_nutrition_benchmarks.csv")
bv <- function(cyc, grp, v) { r <- b[b$cycle == cyc & b$group == grp & b$variable == v, ]; c(r$estimate, r$se) }
bench <- list(
  c("sodium_mg", "Sodium, mg/day", "WHO: below 2,000", 0, FALSE),
  c("potassium_mg", "Potassium, mg/day", "WHO: at least 3,510", 0, FALSE),
  c("na_k_ratio", "Sodium-to-potassium ratio (molar)", "About 1.0 at WHO levels", 2, FALSE),
  c("fibre_g", "Fibre, g/day", "Above 28 (women) / 38 (men)", 1, FALSE),
  c("sfat_pctE", "Saturated fat, % of energy", "DASH: 6% or less", 1, FALSE),
  c("dash_score", "DASH score (0–9)", "Accordant at 4.5 or above", 2, FALSE),
  c("meets_sodium", "Meeting the sodium limit, %", "", 1, TRUE),
  c("meets_potassium", "Meeting the potassium target, %", "", 1, TRUE),
  c("meets_fibre", "Meeting the fibre target, %", "", 1, TRUE),
  c("dash_accordant", "DASH accordant, %", "", 1, TRUE))
t6 <- do.call(rbind, lapply(bench, function(x) {
  row <- data.frame(Measure = x[2], Benchmark = x[3], check.names = FALSE)
  for (cyc in cycles) for (grp in c("Positive deviants", "Comparison")) {
    v <- bv(cyc, grp, x[1]); sc <- if (as.logical(x[5])) 100 else 1; dg <- as.integer(x[4])
    row[[sprintf("%s %s", cyc_lab[[cyc]], tolower(grp))]] <- sprintf("%s (%s)", f1(sc * v[1], dg), f1(sc * v[2], dg))
  }
  row
}))
save(t6, "table6_benchmarks.csv")

# ------------------------------------------------------------------ Table 7 (exploratory nutrients)
# single-nutrient models and the sodium + potassium model, main analysis and the never-told comparison
# group (S1); the energy-adjusted Na:K ratio is repeated for reference. Adjustment as in Table 3.
expl_terms <- c(sodi_per1000_z = "Sodium, mg/1,000 kcal, per SD", pota_per1000_z = "Potassium, mg/1,000 kcal, per SD",
                magn_per1000_z = "Magnesium, mg/1,000 kcal, per SD", calc_per1000_z = "Calcium, mg/1,000 kcal, per SD")
t7_cols <- list(c("2017_2018", "main"), c("2021_2023", "main"),
                c("2017_2018", "sensitivity: unaware comparison group"), c("2021_2023", "sensitivity: unaware comparison group"))
t7_name <- function(x) sprintf("%s %s", cyc_lab[[x[1]]], ifelse(x[2] == "main", "main analysis", "comparison never told of high BP"))
t7 <- data.frame(Exposure = c("Positive deviants / comparison, n",
                              "Reference: sodium-to-potassium ratio, per SD",
                              "Single-nutrient models", paste0("   ", unname(expl_terms)),
                              "Sodium and potassium in the same model",
                              paste0("   ", expl_terms[c("sodi_per1000_z", "pota_per1000_z")])), check.names = FALSE)
for (x in t7_cols) {
  t7[[t7_name(x)]] <- c(n_lab(x[1], x[2]),
                        get_or(x[1], x[2], "All", "single exposure", "na_k_ratio_z"), "",
                        sapply(names(expl_terms), function(tm) get_or(x[1], x[2], "All", "exploratory single nutrient", tm)), "",
                        sapply(c("sodi_per1000_z", "pota_per1000_z"), function(tm)
                          get_or(x[1], x[2], "All", "exploratory sodium + potassium", tm)))
}
save(t7, "table7_exploratory_nutrients.csv")

# ------------------------------------------------------------------ Supplementary
flow <- rd("flow_counts.csv")
s1 <- reshape(flow[, c("cycle", "step", "criterion", "n_remaining")], idvar = c("step", "criterion"), timevar = "cycle", direction = "wide")
s1 <- data.frame(Step = s1$criterion, `2017–2018` = fn(s1$n_remaining.2017_2018), `2021–2023` = fn(s1$n_remaining.2021_2023), check.names = FALSE)
c1 <- rd("checkpoint1_top20_counts.csv"); c1 <- c1[c1$model == "Logistic regression (main)", ]
add <- function(lbl, col, inc = "All") data.frame(Step = lbl,
  `2017–2018` = fn(c1[c1$cycle == "2017_2018" & c1$income == inc, col]),
  `2021–2023` = fn(c1[c1$cycle == "2021_2023" & c1$income == inc, col]), check.names = FALSE)
s1 <- rbind(s1, add("Top 20% of predicted risk", "n_top20"), add("   Positive deviants (normotensive)", "n_positive_deviants"),
            add("   Comparison (hypertensive)", "n_comparison"),
            add("   Positive deviants, PIR below 1.3", "n_positive_deviants", "PIR<1.3"),
            add("   Positive deviants, PIR 1.3 or above", "n_positive_deviants", "PIR>=1.3"),
            add("   Positive deviants, PIR missing", "n_positive_deviants", "Missing"))
s1$Step <- sub("^All participants in DEMO$", "All NHANES participants", s1$Step)
save(s1, "tableS1_flow.csv")

ors <- rd("stage1_lr_odds_ratios.csv")
nice <- c("age 60 vs 40" = "Age 60 vs 40 years", "age 75 vs 60" = "Age 75 vs 60 years", "bmi 30 vs 25" = "BMI 30 vs 25 kg/m²",
          "bmi 35 vs 30" = "BMI 35 vs 30 kg/m²", "sexFemale" = "Female vs male", "raceMexican American" = "Mexican American",
          "raceOther Hispanic" = "Other Hispanic", "raceNH Black" = "Non-Hispanic Black", "raceNH Asian" = "Non-Hispanic Asian",
          "raceOther/multiracial" = "Other or multiracial")
s2 <- data.frame(Predictor = unname(nice[ors$term]), `Odds ratio (95% CI)` = or_ci(ors$OR, ors$lower, ors$upper),
                 p = pfmt(ors$p), check.names = FALSE)
s2$Predictor[5:10] <- c(s2$Predictor[5], paste0("   ", s2$Predictor[6:10]))
s2 <- rbind(s2[1:5, ], data.frame(Predictor = "Race/ethnicity (vs non-Hispanic White)", `Odds ratio (95% CI)` = "", p = "", check.names = FALSE), s2[6:10, ])
save(s2, "tableS2_logistic_model.csv")

ov <- rd("stage1_model_overlap.csv"); tc <- rd("stage1_top20_counts.csv"); tc <- tc[tc$income == "All", ]
imp_e <- rd("stage1_ebm_term_importance.csv"); imp_x <- rd("stage1_xgb_shap_importance.csv"); names(imp_x)[1] <- "term"
s3 <- do.call(rbind, lapply(cycles, function(cy) {
  rows <- data.frame(Cycle = cyc_lab[[cy]], Measure = c("Top 20% of predicted risk, n", "Positive deviants, n"), check.names = FALSE)
  for (m in models) rows[[sub(" \\(main\\)", "", m)]] <- c(fn(tc$n_top20[tc$cycle == cy & tc$model == m]),
                                                             fn(tc$n_positive_deviants[tc$cycle == cy & tc$model == m]))
  rows
}))
s3b <- do.call(rbind, lapply(cycles, function(cy) {
  o <- ov[ov$cycle == cy, ]
  data.frame(Cycle = cyc_lab[[cy]], Pair = sub(" \\(main\\)", "", unique(o$pair)),
             `Jaccard index, top 20%` = sprintf("%.2f", o$jaccard[o$set == "top 20%"]),
             `Jaccard index, positive deviants` = sprintf("%.2f", o$jaccard[o$set == "positive deviants"]), check.names = FALSE)
}))
s3c <- data.frame(Predictor = c("Age", "BMI", "Sex", "Race/ethnicity"),
                  `EBM term importance` = sprintf("%.2f", imp_e$importance[match(c("age", "bmi", "sex", "race"), imp_e$term)]),
                  `XGBoost mean |SHAP|` = sprintf("%.2f", imp_x$mean_abs_shap[match(c("age", "bmi", "sex", "race"), imp_x$term)]),
                  check.names = FALSE)
save(s3, "tableS3a_model_groups.csv"); save(s3b, "tableS3b_model_agreement.csv"); save(s3c, "tableS3c_predictor_importance.csv")

dd <- rd("checkpoint2_diet_descriptives.csv")
dig <- c(kcal = 0, sodium_mg = 0, potassium_mg = 0, na_k_ratio = 2, dash_score = 2, mvpa_min_wk = 0, chol_per1000 = 0,
         magn_per1000 = 0, calc_per1000 = 0, pota_per1000 = 0, sodi_per1000 = 0)
s4 <- do.call(rbind, lapply(unique(dd$variable), function(v) {
  dg <- if (v %in% names(dig)) dig[[v]] else 1
  lab <- dd$label[dd$variable == v][1]
  if (v %in% c("sodi_per1000", "pota_per1000", "magn_per1000", "calc_per1000")) lab <- paste0(lab, " †")
  if (v == "kcal") lab <- paste0(lab, " ‡")
  row <- data.frame(Variable = lab, check.names = FALSE)
  for (cy in cycles) { r <- dd[dd$variable == v & dd$cycle == cy, ]
    row[[sprintf("%s mean (SE)", cyc_lab[[cy]])]] <- sprintf("%s (%s)", f1(r$mean, dg), f1(r$se, max(dg, 1)))
    row[[sprintf("%s median (5th–95th percentile)", cyc_lab[[cy]])]] <- sprintf("%s (%s–%s)", f1(r$median, dg), f1(r$p5, dg), f1(r$p95, dg)) }
  row
}))
save(s4, "tableS4_diet_descriptives.csv")

mi <- rd("checkpoint1_missing_income.csv"); gd <- rd("stage2_group_descriptives.csv"); gd <- gd[gd$analysis == "missing-PIR comparison", ]
gv <- function(cy, k, v, sc = 1, dg = 1) { r <- gd[gd$cycle == cy & gd$term == paste0(k, ":", v), ]; sprintf("%s (%s)", f1(sc * r$estimate, dg), f1(sc * r$se, dg)) }
s5 <- do.call(rbind, lapply(cycles, function(cy) { m <- mi[mi$cycle == cy, ]
  data.frame(Cycle = cyc_lab[[cy]],
             `Missing PIR, n / analytic n` = sprintf("%s / %s", fn(m$n_missing_pir), fn(m$n_analytic)),
             `Unweighted %` = f1(m$unweighted_pct_missing_analytic),
             `Weighted % (SE)` = sprintf("%s (%s)", f1(m$weighted_pct_missing_analytic), f1(m$weighted_se_missing_analytic)),
             `Top 20%: n missing (unweighted %; weighted %)` = sprintf("%s (%s%%; %s%%)", fn(m$n_top20_missing_pir),
                                                                       f1(m$unweighted_pct_missing_top20), f1(m$weighted_pct_missing_top20)),
             `Positive deviants: n missing (unweighted %; weighted %)` = sprintf("%s (%s%%; %s%%)", fn(m$n_pd_missing_pir),
                                                                       f1(m$unweighted_pct_missing_pd), f1(m$weighted_pct_missing_pd)),
             `Age, missing vs reported` = sprintf("%s vs %s", gv(cy, 1, "age"), gv(cy, 0, "age")),
             `BMI, missing vs reported` = sprintf("%s vs %s", gv(cy, 1, "bmi"), gv(cy, 0, "bmi")),
             `Hypertension %, missing vs reported` = sprintf("%s vs %s", gv(cy, 1, "htn", 100), gv(cy, 0, "htn", 100)),
             check.names = FALSE) }))
save(s5, "tableS5_missing_income.csv")

# Table S7: main logistic model within subgroups (apparent in 2017-2018, temporal validation in 2021-2023)
wauc <- function(y, p, w) {             # survey-weighted AUROC (weighted Mann-Whitney, ties counted as 1/2)
  k <- factor(match(p, sort(unique(p))))
  wc <- tapply(w * (y == 1), k, sum); wn <- tapply(w * (y == 0), k, sum)
  wc[is.na(wc)] <- 0; wn[is.na(wn)] <- 0
  sum(wc * (cumsum(wn) - wn + 0.5 * wn)) / (sum(wc) * sum(wn))
}
s7l <- do.call(rbind, lapply(cycles, function(cy) {
  d <- rd(sprintf("analytic_%s.csv", cy))
  d <- merge(d, preds[preds$cycle == cy, c("SEQN", "p_lr")], by = "SEQN", all.x = TRUE)
  d <- d[d$WTDR2D > 0, ]
  d$age_grp <- cut(d$age, c(19, 44, 64, Inf), labels = c("20–44 years", "45–64 years", "65 years or older"))
  d$sex <- ifelse(d$female == 1, "Women", "Men")
  d$race_grp <- ifelse(d$race %in% c("Mexican American", "Other Hispanic"), "Hispanic",
                ifelse(d$race == "NH White", "Non-Hispanic White", ifelse(d$race == "NH Black", "Non-Hispanic Black",
                ifelse(d$race == "NH Asian", "Non-Hispanic Asian", "Other or multiracial"))))
  d$inc_grp <- c("PIR<1.3" = "PIR below 1.3", "PIR>=1.3" = "PIR 1.3 or above", "Missing" = "PIR missing")[d$income]
  d$lp <- qlogis(d$p_lr)
  base <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D, nest = TRUE, data = d)
  specs <- list(c("All", "All", NA), c("Sex", "sex", "Men"), c("Sex", "sex", "Women"),
                c("Age", "age_grp", "20–44 years"), c("Age", "age_grp", "45–64 years"), c("Age", "age_grp", "65 years or older"),
                c("Race/ethnicity", "race_grp", "Non-Hispanic White"), c("Race/ethnicity", "race_grp", "Non-Hispanic Black"),
                c("Race/ethnicity", "race_grp", "Hispanic"), c("Race/ethnicity", "race_grp", "Non-Hispanic Asian"),
                c("Race/ethnicity", "race_grp", "Other or multiracial"),
                c("Income", "inc_grp", "PIR below 1.3"), c("Income", "inc_grp", "PIR 1.3 or above"), c("Income", "inc_grp", "PIR missing"))
  do.call(rbind, lapply(specs, function(s) {
    keep <- d$in_analysis == 1 & (if (is.na(s[3])) TRUE else d[[s[2]]] %in% s[3])
    des <- subset(base, keep)
    a <- d[keep, ]
    obs <- svymean(~htn, des); prd <- svymean(~p_lr, des)
    fit <- svyglm(htn ~ lp, des, family = quasibinomial())
    ci <- confint(fit, df = degf(des))["lp", ]
    data.frame(cycle = cy, group = s[1], level = if (is.na(s[3])) "All participants" else s[3],
               n = sprintf("%s (%s)", fn(nrow(a)), fn(sum(a$htn == 1))),
               op = sprintf("%s / %s", f1(100 * coef(obs)[1]), f1(100 * coef(prd)[1])),
               auc = sprintf("%.3f", wauc(a$htn, a$p_lr, a$WTDR2D)),
               slope = sprintf("%.2f (%.2f–%.2f)", coef(fit)["lp"], ci[1], ci[2]))
  }))
}))
s7 <- do.call(rbind, lapply(unique(s7l$level), function(l) {
  a <- s7l[s7l$level == l & s7l$cycle == "2017_2018", ]; b <- s7l[s7l$level == l & s7l$cycle == "2021_2023", ]
  row <- data.frame(Subgroup = if (a$group == "All") l else paste0("   ", l),
                    `2017–2018 n (hypertension)` = a$n, `2017–2018 observed / predicted, %` = a$op,
                    `2017–2018 AUROC` = a$auc, `2017–2018 calibration slope (95% CI)` = a$slope,
                    `2021–2023 n (hypertension)` = b$n, `2021–2023 observed / predicted, %` = b$op,
                    `2021–2023 AUROC` = b$auc, `2021–2023 calibration slope (95% CI)` = b$slope, check.names = FALSE)
  first <- a$group != "All" && l == s7l$level[s7l$group == a$group][1]
  if (first) rbind(setNames(data.frame(t(c(a$group, rep("", 8)))), names(row)), row) else row
}))
save(s7, "tableS7_subgroup_performance.csv")

cat("Paper tables written to", out, ":", length(list.files(out)), "files\n")
