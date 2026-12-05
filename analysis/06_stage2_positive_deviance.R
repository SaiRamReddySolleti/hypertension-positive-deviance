# 06_stage2_positive_deviance.R
# Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)
#
# Stage 2 (Sections 2.8-2.11): within the top 20% of predicted risk, positive
# deviants (normotensive) vs comparison participants (hypertensive), with
# survey-weighted logistic regression; outcome = positive-deviant status.
#
#   The optional  --selftest  flag runs every code path on randomly permuted
#   positive-deviant labels (results meaningless by design, written to
#   output/selftest/) to check the code independently of the findings.
#   The optional  --no-energy  flag drops total energy from the adjustment set
#   and writes to output/stage2_without_energy/; it reproduces the results
#   reported before the nutritionist's 5 Nov 2026 review, for comparison only.
#
# Models (each adjusted for age and BMI [restricted cubic splines, frozen
# Stage 1 knots], sex, race/ethnicity, education and total energy intake
# [two-day mean kcal/day, per 1,000 kcal]: the multivariable nutrient density
# model of Willett et al. 1997, as specified by the study nutritionist):
#   1. single-exposure models
#   2. mutually adjusted model: Na:K ratio, fibre density, saturated-fat density,
#      alcohol, physical activity, smoking
#   3. DASH model: DASH score alone (shares nutrients with model 2)
#   4. exploratory nutrients (reported separately): sodium, potassium, magnesium
#      and calcium per 1,000 kcal, one at a time, plus sodium and potassium
#      density together (does a Na:K association reflect lower sodium, higher
#      potassium or both?)
# Total energy is an adjustment variable only, never an exposure.
# Continuous exposures: OR per SD (SD = survey-weighted SD in the 2017-2018
# analytic sample, used in both cycles so ORs are comparable).
# Inference: Taylor linearisation, t intervals with df = degf(design).
#
# Balance after matching: every standardised mean difference (age, BMI, sex,
# race/ethnicity, education, total energy) must be below 0.1 (Section 2.10).
# Analyses: main; income-stratified (PIR < 1.3 vs >= 1.3) with income x exposure
# Wald tests; sensitivity -- (1) unaware comparison group (BPQ020 = No),
# (2) 1:2 propensity-score matching, (3) 140/90 threshold, (4) EBM- and
# XGBoost-defined top 20%, (5) top 10% and top 25%; replication in 2021-2023
# (own-cycle cut-off, plus the 2017-2018 cut-off applied directly).
#
# Usage:  Rscript 06_stage2_positive_deviance.R              (run from analysis/)
#         Rscript 06_stage2_positive_deviance.R --selftest   (permuted labels, code check only)

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")
args <- commandArgs(trailingOnly = TRUE)
SELFTEST <- "--selftest" %in% args
NO_ENERGY <- "--no-energy" %in% args
out <- if (SELFTEST) file.path("output", "selftest") else if (NO_ENERGY) file.path("output", "stage2_without_energy") else "output"
dir.create(out, showWarnings = FALSE)
set.seed(2026)

race_levels <- c("NH White", "Mexican American", "Other Hispanic", "NH Black", "NH Asian", "Other/multiracial")
educ_levels <- c("College graduate+", "Some college/AA", "HS/GED", "Less than HS")
kn <- read.csv(file.path("output", "stage1_lr_knots.csv"))
K <- list(age = kn$value[kn$variable == "age"], bmi = kn$value[kn$variable == "bmi"])
rcs3 <- function(x, k) {
  p3 <- function(u) pmax(u, 0)^3
  (p3(x - k[1]) - p3(x - k[2]) * (k[3] - k[1]) / (k[3] - k[2]) +
     p3(x - k[3]) * (k[2] - k[1]) / (k[3] - k[2])) / (k[3] - k[1])^2
}
preds <- read.csv(file.path("output", "stage1_predictions.csv"), stringsAsFactors = FALSE)

load_cycle <- function(cyc) {
  d <- read.csv(file.path("output", sprintf("analytic_%s.csv", cyc)), stringsAsFactors = FALSE)
  d <- merge(d, preds[preds$cycle == cyc, c("SEQN", "p_lr", "p_ebm", "p_xgb")], by = "SEQN", all.x = TRUE)
  d <- d[d$WTDR2D > 0, ]
  d$age_nl <- rcs3(d$age, K$age); d$bmi_nl <- rcs3(d$bmi, K$bmi)
  d$sex <- factor(ifelse(d$female == 1, "Female", "Male"), levels = c("Male", "Female"))
  d$race <- factor(d$race, levels = race_levels)
  d$educ <- factor(d$educ, levels = educ_levels)
  d$alcohol <- factor(d$alcohol, levels = c("Non-drinker", "Moderate", "Heavy"))
  d$smoking <- factor(d$smoking, levels = c("Never", "Former", "Current"))
  d$alcohol2 <- factor(ifelse(d$alcohol == "Non-drinker", "Non-drinker", "Drinker"), levels = c("Non-drinker", "Drinker"))
  d$smoking2 <- factor(ifelse(d$smoking == "Never", "Never", "Ever"), levels = c("Never", "Ever"))
  d$pa_meets <- factor(ifelse(d$pa_meets == 1, "Meets 150 min/wk", "Below 150 min/wk"),
                       levels = c("Below 150 min/wk", "Meets 150 min/wk"))
  d$income2 <- factor(ifelse(d$income == "Missing", NA, d$income), levels = c("PIR>=1.3", "PIR<1.3"))
  d$kcal_1000 <- d$kcal / 1000                     # total energy, two-day mean, per 1,000 kcal/day (adjustment)
  # Objective 7 benchmarks (Section 2.13): WHO sodium < 2,000 mg and potassium >= 3,510 mg/day,
  # fibre > 28 g (women) / 38 g (men) per day (Jama et al., 2024), DASH score >= 4.5 (Mellen et al., 2008)
  d$fibre_g <- d$fibre_per1000 * d$kcal / 1000
  d$fibre_target <- ifelse(d$female == 1, 28, 38)
  d$meets_sodium <- as.numeric(d$sodium_mg < 2000)
  d$meets_potassium <- as.numeric(d$potassium_mg >= 3510)
  d$meets_nak <- as.numeric(d$na_k_ratio <= 1)
  d$meets_fibre <- as.numeric(d$fibre_g > d$fibre_target)
  d$sodium_pct_bench <- 100 * d$sodium_mg / 2000
  d$potassium_pct_bench <- 100 * d$potassium_mg / 3510
  d$fibre_pct_bench <- 100 * d$fibre_g / d$fibre_target
  d$dash_pct_bench <- 100 * d$dash_score / 4.5
  for (v in grep("^dash_.*_(pctE|per1000)$", names(d), value = TRUE)) d[[paste0("met_", v)]] <- as.numeric(d[[v]] == 1)
  d
}
base_design <- function(d) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D, nest = TRUE, data = d)
wquant <- function(des, v, q) as.numeric(coef(svyquantile(as.formula(paste0("~", v)), des, q, qrule = "math")))

dev <- load_cycle("2017_2018"); val <- load_cycle("2021_2023")

# per-SD scaling from the 2017-2018 analytic sample
cont <- c(na_k_ratio = "Na:K ratio", fibre_per1000 = "Fibre per 1,000 kcal",
          satfat_per1000 = "Saturated fat per 1,000 kcal", dash_score = "DASH score",
          # exploratory exposures (nutritionist, 5 Nov 2026): mg per 1,000 kcal
          sodi_per1000 = "Sodium per 1,000 kcal", pota_per1000 = "Potassium per 1,000 kcal",
          magn_per1000 = "Magnesium per 1,000 kcal", calc_per1000 = "Calcium per 1,000 kcal")
des_dev_all <- subset(base_design(dev), in_analysis == 1)
SD <- sapply(names(cont), function(v) sqrt(as.numeric(coef(svyvar(as.formula(paste0("~", v)), des_dev_all))[1])))
write.csv(data.frame(variable = names(SD), sd_2017_2018 = SD), file.path(out, "stage2_sd_scaling.csv"), row.names = FALSE)
for (v in names(cont)) { dev[[paste0(v, "_z")]] <- dev[[v]] / SD[[v]]; val[[paste0(v, "_z")]] <- val[[v]] / SD[[v]] }

exposures <- list(na_k = "na_k_ratio_z", fibre = "fibre_per1000_z", satfat = "satfat_per1000_z",
                  dash = "dash_score_z", alcohol = "alcohol", pa = "pa_meets", smoking = "smoking")
mutual <- c("na_k_ratio_z", "fibre_per1000_z", "satfat_per1000_z", "alcohol", "pa_meets", "smoking")
exploratory <- list(sodium = "sodi_per1000_z", potassium = "pota_per1000_z",
                    magnesium = "magn_per1000_z", calcium = "calc_per1000_z")
joint_na_k <- c("sodi_per1000_z", "pota_per1000_z")
adjust_base <- "age + age_nl + bmi + bmi_nl + sex + race + educ"
adjust <- if (NO_ENERGY) adjust_base else paste(adjust_base, "+ kcal_1000")

# group definition: top fraction of a model's risk, outcome definition, comparison restriction
define_groups <- function(d, risk = "p_lr", frac = 0.20, outcome = "htn", cutoff = NULL,
                          unaware_only = FALSE) {
  des <- subset(base_design(d), in_analysis == 1)
  cut <- if (is.null(cutoff)) wquant(des, risk, 1 - frac) else cutoff
  top <- d$in_analysis == 1 & !is.na(d[[risk]]) & d[[risk]] > cut
  d$pd <- ifelse(top, as.integer(d[[outcome]] == 0), NA)
  if (unaware_only) d$pd[!is.na(d$pd) & d$pd == 0 & !(d$ever_told_hbp %in% 0)] <- NA
  if (SELFTEST) { i <- which(!is.na(d$pd)); d$pd[i] <- sample(d$pd[i]) }
  d$in_stage2 <- as.integer(!is.na(d$pd))
  attr(d, "cutoff") <- cut
  d
}

# ---- sparse categories (Section 2.8: "sparse categories are combined") ----------------
# Race/ethnicity (adjustment): collapsed step by step while any race x group cell in the
# analysed rows has fewer than 10 participants: 6 groups -> 4 -> 3 -> 2.
RACE_STEPS <- list(
  "4 groups" = c("NH White" = "NH White", "NH Black" = "NH Black", "Mexican American" = "Hispanic",
                 "Other Hispanic" = "Hispanic", "NH Asian" = "NH Asian/other", "Other/multiracial" = "NH Asian/other"),
  "3 groups" = c("NH White" = "NH White", "NH Black" = "NH Black", "Mexican American" = "Hispanic/other",
                 "Other Hispanic" = "Hispanic/other", "NH Asian" = "Hispanic/other", "Other/multiracial" = "Hispanic/other"),
  "2 groups" = c("NH White" = "NH White", "NH Black" = "Other", "Mexican American" = "Other",
                 "Other Hispanic" = "Other", "NH Asian" = "Other", "Other/multiracial" = "Other"))
collapse_sparse <- function(d, rows) {
  orig <- as.character(d$race)
  attr(d, "race_coding") <- "6 groups"
  for (step in names(RACE_STEPS)) {
    tab <- table(droplevels(d$race[rows]), d$pd[rows])
    if (all(tab >= 10)) break
    map <- RACE_STEPS[[step]]
    d$race <- factor(unname(map[orig]), levels = unique(unname(map)))
    attr(d, "race_coding") <- step
  }
  d
}
# Categorical exposures: if any category x group cell has fewer than 5 participants, adjacent
# categories are combined (alcohol: drinker vs non-drinker; smoking: ever vs never); if the
# combined variable is still sparse (or the exposure is binary), it is reported as not estimable.
CAT_FALLBACK <- list(alcohol = "alcohol2", smoking = "smoking2", pa_meets = NA_character_)
cells_ok <- function(d, rows, x) {
  tab <- table(droplevels(d[[x]][rows]), d$pd[rows])
  nrow(tab) > 1 && ncol(tab) == 2 && all(tab >= 5)
}
choose_var <- function(d, rows_list, v) {
  if (!(v %in% names(CAT_FALLBACK))) return(v)
  if (all(sapply(rows_list, function(r) cells_ok(d, r, v)))) return(v)
  fb <- CAT_FALLBACK[[v]]
  if (!is.na(fb) && all(sapply(rows_list, function(r) cells_ok(d, r, fb)))) return(fb)
  NA_character_
}
note_for <- function(orig, used) ifelse(is.na(used), "not estimable: fewer than 5 in a category",
                                        ifelse(used != orig, paste("categories combined:", used), ""))

full_models <- list()   # every coefficient of the main-analysis models, so the adjustment set can be checked
fit_or <- function(des, rhs, ddf, keep, log_as = NULL) {
  f <- svyglm(as.formula(paste("pd ~", rhs)), design = des, family = quasibinomial())
  b <- coef(f); s <- SE(f); tq <- qt(.975, ddf)
  if (!is.null(log_as))
    full_models[[length(full_models) + 1]] <<- data.frame(
      log_as, formula = paste("pd ~", rhs), term = names(b), estimate = b, se = s, OR = exp(b),
      lower = exp(b - tq * s), upper = exp(b + tq * s), p = 2 * pt(-abs(b / s), ddf), row.names = NULL)
  i <- grep(paste0("^(", paste(keep, collapse = "|"), ")"), names(b))
  data.frame(term = names(b)[i], OR = exp(b[i]), lower = exp(b[i] - tq * s[i]),
             upper = exp(b[i] + tq * s[i]), p = 2 * pt(-abs(b[i] / s[i]), ddf), row.names = NULL)
}

run_models <- function(d, label, cyc, income_level = NULL) {
  lg <- function(model, exposure)            # log full coefficient tables for the main analysis only
    if (label == "main" && is.null(income_level)) data.frame(cycle = cyc, model = model, exposure = exposure) else NULL
  rows <- d$in_stage2 == 1 & (if (is.null(income_level)) TRUE else d$income2 %in% income_level)
  d <- collapse_sparse(d, rows)
  d$sel <- as.integer(rows)
  des <- subset(base_design(d), sel == 1)
  ddf <- degf(des)
  used <- sapply(unname(unlist(exposures)), function(v) choose_var(d, list(rows), v), USE.NAMES = TRUE)
  res <- list()
  for (e in names(exposures)) {
    v <- exposures[[e]]; u <- used[[v]]
    res[[e]] <- if (is.na(u))
      data.frame(model = "single exposure", exposure = e, term = v, OR = NA, lower = NA, upper = NA, p = NA,
                 note = note_for(v, u))
    else cbind(model = "single exposure", exposure = e,
               fit_or(des, paste(u, "+", adjust), ddf, u, lg("single exposure", e)), note = note_for(v, u))
  }
  mu <- used[mutual]; notes <- note_for(mutual, mu); notes <- paste(unique(notes[notes != ""]), collapse = "; ")
  mu <- mu[!is.na(mu)]
  res$mutual <- cbind(model = "mutually adjusted", exposure = "all",
                      fit_or(des, paste(paste(mu, collapse = " + "), "+", adjust), ddf, mu,
                             lg("mutually adjusted", "all")), note = notes)
  # exploratory nutrients (per 1,000 kcal, per SD): one at a time, then sodium + potassium together
  for (e in names(exploratory)) {
    v <- exploratory[[e]]
    res[[paste0("expl_", e)]] <- cbind(model = "exploratory single nutrient", exposure = e,
                                       fit_or(des, paste(v, "+", adjust), ddf, v,
                                              lg("exploratory single nutrient", e)), note = "")
  }
  res$expl_joint <- cbind(model = "exploratory sodium + potassium", exposure = "sodium and potassium",
                          fit_or(des, paste(paste(joint_na_k, collapse = " + "), "+", adjust), ddf, joint_na_k,
                                 lg("exploratory sodium + potassium", "sodium and potassium")), note = "")
  out_df <- do.call(rbind, res)
  cbind(cycle = cyc, analysis = label,
        income = if (is.null(income_level)) "All" else income_level,
        n_pd = sum(d$pd[rows] == 1), n_comparison = sum(d$pd[rows] == 0),
        race_coding = attr(d, "race_coding"), design_df = ddf, out_df, adjustment = adjust, row.names = NULL)
}

interaction_tests <- function(d, cyc) {
  rows <- d$in_stage2 == 1 & !is.na(d$income2)
  strata <- lapply(levels(d$income2), function(l) rows & d$income2 %in% l)
  d <- collapse_sparse(d, rows)
  d$sel <- as.integer(rows)
  des <- subset(base_design(d), sel == 1)
  ddf <- degf(des)
  do.call(rbind, lapply(names(exposures), function(e) {
    v <- exposures[[e]]; u <- choose_var(d, strata, v)       # must be estimable in both income levels
    p <- if (is.na(u)) NA else {
      f <- svyglm(as.formula(paste("pd ~", u, "* income2 +", adjust)), design = des, family = quasibinomial())
      regTermTest(f, as.formula(paste0("~", u, ":income2")), df = ddf)$p
    }
    data.frame(cycle = cyc, exposure = e, variable_used = ifelse(is.na(u), v, u), wald_p = p,
               note = note_for(v, u), race_coding = attr(d, "race_coding"))
  }))
}

describe_groups <- function(d, cyc, label) {
  des <- subset(base_design(d), in_stage2 == 1)
  vars <- c("age", "bmi", "sbp", "dbp", "na_k_ratio", "sodium_mg", "potassium_mg", "fibre_per1000",
            "satfat_per1000", "dash_score", "drinks_per_week", "mvpa_min_wk")
  m <- svyby(as.formula(paste("~", paste(vars, collapse = "+"))), ~pd, des, svymean, na.rm = TRUE)
  cats <- lapply(c("sex", "race", "educ", "income", "alcohol", "pa_meets", "smoking"), function(v)
    svyby(as.formula(paste0("~", v)), ~pd, des, svymean, na.rm = TRUE))
  long <- function(x) {
    est <- coef(x); se <- suppressWarnings(sqrt(diag(vcov(x))))[names(est)]
    data.frame(cycle = cyc, analysis = label, term = names(est), estimate = est, se = se, row.names = NULL)
  }
  # added Nov 2026 (separate call, so the estimates above are unchanged): energy, exploratory nutrient
  # densities, medication and diagnosis status
  extra <- svyby(~kcal + sodi_per1000 + pota_per1000 + magn_per1000 + calc_per1000 + med + ever_told_hbp,
                 ~pd, des, svymean, na.rm = TRUE)
  rbind(long(m), do.call(rbind, lapply(cats, long)), long(extra))
}

# nutrition benchmarks by group (Objective 7): weighted means and shares meeting each benchmark
benchmarks <- function(d, cyc) {
  des <- subset(base_design(d), in_stage2 == 1)
  vars <- c("sodium_mg", "potassium_mg", "na_k_ratio", "fibre_g", "fibre_per1000", "satfat_per1000", "sfat_pctE",
            "dash_score", "meets_sodium", "meets_potassium", "meets_nak", "meets_fibre", "dash_accordant",
            "sodium_pct_bench", "potassium_pct_bench", "fibre_pct_bench", "dash_pct_bench",
            grep("^met_dash_", names(d), value = TRUE))
  x <- svyby(as.formula(paste("~", paste(vars, collapse = "+"))), ~pd, des, svymean, na.rm = TRUE)
  # added Nov 2026 (separate call): energy, exploratory nutrient densities, medication, diagnosis
  x2 <- svyby(~kcal + sodi_per1000 + pota_per1000 + magn_per1000 + calc_per1000 + med + ever_told_hbp,
              ~pd, des, svymean, na.rm = TRUE)
  do.call(rbind, lapply(list(x, x2), function(x) {
    est <- coef(x); se <- suppressWarnings(sqrt(diag(vcov(x))))[names(est)]
    data.frame(cycle = cyc, group = ifelse(sub(":.*", "", names(est)) == "1", "Positive deviants", "Comparison"),
               variable = sub("^[01]:", "", names(est)), estimate = est, se = se, row.names = NULL)
  }))
}

# simple 1:2 nearest-neighbour propensity matching without replacement (caliper 0.2 SD of logit PS);
# the survey weight enters the propensity model as a covariate (DuGoff et al., 2014).
# Total energy (Nov 2026): the propensity model keeps the pre-specified variables; energy is added to the
# balance check (every SMD < 0.1) and as a covariate in the matched outcome models. Adding energy to the
# propensity model instead was checked (ps_rhs = adjust): it gave worse balance on energy in 2017-2018
# (SMD 0.12, above 0.1) because energy is barely related to positive-deviant status; that check is
# rerun every time and written to stage2_matching_balance.csv.
match_1to2 <- function(d, ps_rhs = adjust_base) {
  s <- d[d$in_stage2 == 1, ]
  ps <- glm(as.formula(paste("pd ~", ps_rhs, "+ log(WTDR2D)")), data = s, family = binomial())
  s$lps <- predict(ps)
  cal <- 0.2 * sd(s$lps)
  tr <- s[s$pd == 1, ]; ctl <- s[s$pd == 0, ]
  tr <- tr[order(-tr$lps), ]; used <- rep(FALSE, nrow(ctl)); s$set <- NA
  for (i in seq_len(nrow(tr))) {
    dist <- abs(ctl$lps - tr$lps[i]); dist[used] <- Inf
    j <- order(dist)[1:2]; j <- j[dist[j] <= cal]
    if (length(j) == 0) next
    used[j] <- TRUE
    s$set[s$SEQN == tr$SEQN[i]] <- i; s$set[match(ctl$SEQN[j], s$SEQN)] <- i
  }
  m <- s[!is.na(s$set), ]
  X <- model.matrix(as.formula(paste("~ age + bmi + sex + race + educ", if (!NO_ENERGY) "+ kcal_1000")),
                    data = m)[, -1, drop = FALSE]
  smd <- apply(X, 2, function(x)
    (mean(x[m$pd == 1]) - mean(x[m$pd == 0])) / sqrt((var(x[m$pd == 1]) + var(x[m$pd == 0])) / 2))
  des <- svydesign(ids = ~set, weights = ~1, data = m)        # matched sets as clusters
  res <- do.call(rbind, lapply(names(exposures), function(e) {
    v <- exposures[[e]]; u <- choose_var(m, list(rep(TRUE, nrow(m))), v)
    if (is.na(u)) return(data.frame(exposure = e, term = v, OR = NA, lower = NA, upper = NA, p = NA, note = note_for(v, u)))
    f <- svyglm(as.formula(paste("pd ~", u, if (!NO_ENERGY) "+ kcal_1000")), design = des, family = quasibinomial())
    b <- coef(f); s_ <- SE(f); i <- grep(paste0("^", u), names(b))
    data.frame(exposure = e, term = names(b)[i], OR = exp(b[i]), lower = exp(b[i] - 1.96 * s_[i]),
               upper = exp(b[i] + 1.96 * s_[i]), p = 2 * pnorm(-abs(b[i] / s_[i])), note = note_for(v, u), row.names = NULL)
  }))
  list(results = res, n_pd = sum(m$pd == 1), n_comparison = sum(m$pd == 0),
       max_abs_smd = max(abs(smd)), smd = smd)
}

results <- list(); inter <- list(); desc <- list(); meta <- list(); bench <- list(); balance <- list()
for (cyc in c("2017_2018", "2021_2023")) {
  d0 <- if (cyc == "2017_2018") dev else val
  add <- function(d, label) {
    results[[length(results) + 1]] <<- run_models(d, label, cyc)
    meta[[length(meta) + 1]] <<- data.frame(cycle = cyc, analysis = label, cutoff = attr(d, "cutoff"),
                                            n_pd = sum(d$pd == 1, na.rm = TRUE), n_comparison = sum(d$pd == 0, na.rm = TRUE))
  }
  main <- define_groups(d0)
  add(main, "main")
  desc[[cyc]] <- describe_groups(main, cyc, "main")
  bench[[cyc]] <- benchmarks(main, cyc)
  for (lev in c("PIR<1.3", "PIR>=1.3")) results[[length(results) + 1]] <- run_models(main, "income-stratified", cyc, lev)
  inter[[cyc]] <- interaction_tests(main, cyc)
  # missing income: characteristics vs participants with income data (Section 2.9)
  dm <- main; dm$pir_missing <- as.integer(dm$income == "Missing")
  desc[[paste(cyc, "pir")]] <- {
    des <- subset(base_design(dm), in_analysis == 1)
    x <- svyby(~age + bmi + htn + female, ~pir_missing, des, svymean, na.rm = TRUE)
    data.frame(cycle = cyc, analysis = "missing-PIR comparison", term = names(coef(x)), estimate = coef(x),
               se = suppressWarnings(sqrt(diag(vcov(x))))[names(coef(x))], row.names = NULL)
  }
  add(define_groups(d0, unaware_only = TRUE), "sensitivity: unaware comparison group")
  add(define_groups(d0, outcome = "htn140"), "sensitivity: 140/90 threshold")
  add(define_groups(d0, risk = "p_ebm"), "sensitivity: EBM top 20%")
  add(define_groups(d0, risk = "p_xgb"), "sensitivity: XGBoost top 20%")
  add(define_groups(d0, frac = 0.10), "sensitivity: top 10%")
  add(define_groups(d0, frac = 0.25), "sensitivity: top 25%")
  if (cyc == "2021_2023") {
    cut_dev <- wquant(subset(base_design(dev), in_analysis == 1), "p_lr", 0.80)
    add(define_groups(d0, cutoff = cut_dev), "replication check: 2017-2018 cut-off")
  }
  mt <- match_1to2(collapse_sparse(main, main$in_stage2 %in% 1))
  balance[[cyc]] <- data.frame(cycle = cyc, propensity_model = paste(adjust_base, "+ log(WTDR2D)"),
                               used_for_results = "yes", covariate = names(mt$smd), smd = unname(mt$smd),
                               n_pd = mt$n_pd, n_comparison = mt$n_comparison)
  if (!NO_ENERGY) {                                  # check only: energy inside the propensity model
    mt_alt <- match_1to2(collapse_sparse(main, main$in_stage2 %in% 1), ps_rhs = adjust)
    balance[[paste(cyc, "alt")]] <- data.frame(cycle = cyc, propensity_model = paste(adjust, "+ log(WTDR2D)"),
                                               used_for_results = "no (check)", covariate = names(mt_alt$smd),
                                               smd = unname(mt_alt$smd), n_pd = mt_alt$n_pd,
                                               n_comparison = mt_alt$n_comparison)
  }
  results[[length(results) + 1]] <- cbind(cycle = cyc, analysis = "sensitivity: 1:2 matching", income = "All",
                                          n_pd = mt$n_pd, n_comparison = mt$n_comparison, race_coding = NA,
                                          design_df = NA,
                                          model = if (NO_ENERGY) "matched, unadjusted" else "matched, energy-adjusted",
                                          mt$results, adjustment = if (NO_ENERGY) "none (matched)" else "kcal_1000 (matched)")
  meta[[length(meta) + 1]] <- data.frame(cycle = cyc, analysis = sprintf("matching (max abs SMD = %.3f; balance %s)", mt$max_abs_smd,
                                                                           ifelse(mt$max_abs_smd < 0.1, "accepted", "NOT accepted")),
                                         cutoff = NA, n_pd = mt$n_pd, n_comparison = mt$n_comparison)
}
# note: the 140/90 sensitivity keeps the 130/80 risk model and redefines the outcome only

res <- do.call(rbind, results)
write.csv(do.call(rbind, bench), file.path(out, "stage2_nutrition_benchmarks.csv"), row.names = FALSE)
write.csv(res, file.path(out, "stage2_results.csv"), row.names = FALSE)
write.csv(do.call(rbind, inter), file.path(out, "stage2_income_interaction_tests.csv"), row.names = FALSE)
write.csv(do.call(rbind, desc), file.path(out, "stage2_group_descriptives.csv"), row.names = FALSE)
write.csv(do.call(rbind, meta), file.path(out, "stage2_group_sizes.csv"), row.names = FALSE)
write.csv(do.call(rbind, balance), file.path(out, "stage2_matching_balance.csv"), row.names = FALSE)
write.csv(do.call(rbind, full_models), file.path(out, "stage2_main_models_all_coefficients.csv"), row.names = FALSE)

# model log: formulas actually fitted, and the energy term in the main single-exposure models
fm <- do.call(rbind, full_models)
log_lines <- c(
  sprintf("Stage 2 model log  (%s)", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("Mode: %s", if (SELFTEST) "SELF-TEST, permuted labels" else if (NO_ENERGY) "WITHOUT energy adjustment (comparison only)" else "main (energy-adjusted)"),
  "", sprintf("Adjustment set in every survey-weighted Stage 2 model:  %s", adjust),
  "  age_nl, bmi_nl = restricted cubic spline terms (Stage 1 knots); kcal_1000 = two-day mean energy intake / 1,000",
  sprintf("Exposures:              %s", paste(unlist(exposures), collapse = ", ")),
  sprintf("Mutually adjusted:      %s", paste(mutual, collapse = " + ")),
  sprintf("Exploratory nutrients:  %s (one at a time), and %s together", paste(unlist(exploratory), collapse = ", "),
          paste(joint_na_k, collapse = " + ")),
  sprintf("Matching propensity model: pd ~ %s + log(WTDR2D); balance checked on age, BMI, sex, race/ethnicity, education%s; matched outcome model: pd ~ exposure%s",
          adjust_base, if (NO_ENERGY) "" else ", energy", if (NO_ENERGY) "" else " + kcal_1000"),
  sprintf("Per-SD scaling (2017-2018 survey-weighted SD): %s",
          paste(sprintf("%s = %.4g", names(SD), SD), collapse = "; ")),
  "", "Formulas fitted in the main analysis:")
for (k in unique(paste(fm$cycle, fm$formula))) log_lines <- c(log_lines, paste("  ", k))
if (!NO_ENERGY) {
  ek <- fm[fm$term == "kcal_1000", ]
  log_lines <- c(log_lines, "", "Energy term (OR per 1,000 kcal/day) in each main-analysis model:",
                 sprintf("  %s  %-32s %-22s OR %.3f (%.3f-%.3f), p = %.3f", ek$cycle, ek$model, ek$exposure,
                         ek$OR, ek$lower, ek$upper, ek$p))
}
writeLines(log_lines, file.path(out, "stage2_model_log.txt"))
cat(log_lines, sep = "\n")
cat(if (SELFTEST) "Self-test (permuted labels; results meaningless) finished:" else "Stage 2 finished:",
    nrow(res), "estimates written to", out, "\n")
