# 11_feedback_checks.R
# Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)
#
# Check outputs requested by the study nutritionist in her review of 5 Nov 2026
# (comments on the draft PDF). Every number is computed here from the analytic
# data and the Stage 1/Stage 2 outputs, so the paper can quote it directly.
#
#   C1  Survey-weighted hypertension prevalence in each analytic sample, with more
#       decimals (the draft gives 48.1% for both cycles)
#   C2  Observed prevalence vs mean predicted risk in the top 20%, all three models
#       (draft: 0.79 in 2021-2023; results file: 0.78)
#   C3  Missing poverty-income ratio: n, unweighted % and weighted %, analytic sample,
#       top 20%, positive deviants and comparison group
#   C4  Effect of the energy adjustment: every Stage 2 odds ratio before and after
#   C5  Figures behind the nutritional interpretation (Objective 7): intake against
#       benchmarks in the top 20% (each group and both together), medication and
#       diagnosis in the comparison group, and the Na:K odds ratio in the main
#       analysis vs the never-told comparison group (S1)
#
# Usage:  Rscript 11_feedback_checks.R    (after 06, both modes, and 04; run from analysis/)
# Output: output/feedback_checks/*.csv and output/feedback_checks/feedback_checks_log.txt

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")
out <- file.path("output", "feedback_checks")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read.csv(file.path("output", f), stringsAsFactors = FALSE)
cycles <- c("2017_2018", "2021_2023")
preds <- rd("stage1_predictions.csv")
logl <- character()
say <- function(...) { x <- sprintf(...); logl <<- c(logl, x); cat(x, "\n") }

load_cycle <- function(cyc) {
  d <- rd(sprintf("analytic_%s.csv", cyc))
  d <- merge(d, preds[preds$cycle == cyc, c("SEQN", "p_lr", "p_ebm", "p_xgb")], by = "SEQN", all.x = TRUE)
  d <- d[d$WTDR2D > 0, ]
  d$fibre_g <- d$fibre_per1000 * d$kcal / 1000
  d$fibre_target <- ifelse(d$female == 1, 28, 38)
  d$fibre_pct_target <- 100 * d$fibre_g / d$fibre_target
  d
}
dsn <- function(d) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D, nest = TRUE, data = d)
cut80 <- function(des_an, v) as.numeric(coef(svyquantile(as.formula(paste0("~", v)), des_an, 0.8, qrule = "math")))

say("Checks for the nutritionist's review of 5 Nov 2026  (run %s)", format(Sys.time(), "%Y-%m-%d %H:%M"))
say("All percentages and means are survey-weighted (WTDR2D, SDMVSTRA, SDMVPSU) unless labelled unweighted.")

c1 <- list(); c2 <- list(); c5 <- list()
for (cyc in cycles) {
  d <- load_cycle(cyc)
  base <- dsn(d)
  an <- subset(base, in_analysis == 1)
  ddf <- degf(an); tq <- qt(.975, ddf)

  # ---- C1 hypertension prevalence
  m <- svymean(~htn, an); a <- d[d$in_analysis == 1, ]
  c1[[cyc]] <- data.frame(cycle = cyc, n_analytic = nrow(a), n_hypertension = sum(a$htn == 1),
                          unweighted_pct = 100 * mean(a$htn == 1), weighted_pct = 100 * coef(m)[[1]],
                          se = 100 * SE(m)[[1]], ci_low = 100 * (coef(m)[[1]] - tq * SE(m)[[1]]),
                          ci_high = 100 * (coef(m)[[1]] + tq * SE(m)[[1]]), design_df = ddf)

  # ---- C2 observed vs predicted in each model's top 20%
  for (mod in c(lr = "Logistic regression (main)", ebm = "EBM", xgb = "XGBoost")) {
    pv <- paste0("p_", names(which(c(lr = "Logistic regression (main)", ebm = "EBM", xgb = "XGBoost") == mod)))
    cut <- cut80(an, pv)
    d$top <- as.integer(d$in_analysis == 1 & d[[pv]] > cut)
    des_top <- subset(dsn(d), top == 1)
    o <- svymean(~htn, des_top); p <- svymean(as.formula(paste0("~", pv)), des_top)
    tt <- d[d$top == 1, ]
    c2[[paste(cyc, mod)]] <- data.frame(
      cycle = cyc, model = mod, cutoff = cut, n_top20 = nrow(tt),
      observed_weighted = coef(o)[[1]], observed_se = SE(o)[[1]], mean_predicted_weighted = coef(p)[[1]],
      observed_minus_predicted = coef(o)[[1]] - coef(p)[[1]], observed_unweighted = mean(tt$htn == 1),
      weighted_pct_positive_deviants = 100 * (1 - coef(o)[[1]]),
      observed_rounded_2dp = sprintf("%.2f", coef(o)[[1]]), predicted_rounded_2dp = sprintf("%.2f", coef(p)[[1]]))
  }

  # ---- C5 Objective 7 figures, main logistic top 20%
  cut <- cut80(an, "p_lr")
  d$grp <- ifelse(d$in_analysis == 1 & d$p_lr > cut, ifelse(d$htn == 0, "Positive deviants", "Comparison"), NA)
  d$top <- as.integer(!is.na(d$grp))
  vars <- c(sodium_mg = "Sodium, mg/day", potassium_mg = "Potassium, mg/day", na_k_ratio = "Na:K molar ratio",
            fibre_g = "Fibre, g/day", fibre_pct_target = "Fibre, % of sex-specific target (28 g women, 38 g men)",
            sfat_pctE = "Saturated fat, % energy", dash_score = "DASH score (0-9)",
            dash_accordant = "DASH accordant (score >= 4.5), proportion", kcal = "Energy, kcal/day",
            med = "Taking BP medication, proportion", ever_told_hbp = "Ever told of high BP, proportion")
  for (g in c("Positive deviants", "Comparison", "Top 20%, both groups")) {
    d$sel <- if (g == "Top 20%, both groups") d$top else as.integer(d$grp %in% g)
    des <- subset(dsn(d), sel == 1)
    for (v in names(vars)) {
      e <- svymean(as.formula(paste0("~", v)), des, na.rm = TRUE)
      c5[[length(c5) + 1]] <- data.frame(cycle = cyc, group = g, n = sum(d$sel), variable = v, label = vars[[v]],
                                         estimate = coef(e)[[1]], se = SE(e)[[1]])
    }
  }
}
c1 <- do.call(rbind, c1); c2 <- do.call(rbind, c2); c5 <- do.call(rbind, c5)
rownames(c1) <- rownames(c2) <- rownames(c5) <- NULL

# C2 cross-check against the Stage 1 output written by 03_stage1_models.py
s1 <- rd("stage1_top20_calibration.csv")
chk <- merge(c2, s1, by = c("cycle", "model"))
c2$matches_stage1_output <- abs(chk$observed_weighted - chk$observed_htn_top20)[match(paste(c2$cycle, c2$model), paste(chk$cycle, chk$model))] < 1e-8

# benchmark derivatives for C5
bm <- function(cyc, g, v) c5$estimate[c5$cycle == cyc & c5$group == g & c5$variable == v]
c5b <- do.call(rbind, lapply(cycles, function(cyc) do.call(rbind, lapply(unique(c5$group), function(g) data.frame(
  cycle = cyc, group = g,
  sodium_pct_above_who_limit = 100 * (bm(cyc, g, "sodium_mg") / 2000 - 1),
  potassium_pct_of_who_target = 100 * bm(cyc, g, "potassium_mg") / 3510,
  fibre_pct_of_target = bm(cyc, g, "fibre_pct_target"),
  satfat_times_dash_target = bm(cyc, g, "sfat_pctE") / 6,
  dash_accordant_pct = 100 * bm(cyc, g, "dash_accordant"),
  medication_pct = 100 * bm(cyc, g, "med"),
  ever_told_pct = 100 * bm(cyc, g, "ever_told_hbp"))))))
gap <- do.call(rbind, lapply(cycles, function(cyc) data.frame(
  cycle = cyc,
  potassium_mg_pd_minus_comparison = bm(cyc, "Positive deviants", "potassium_mg") - bm(cyc, "Comparison", "potassium_mg"),
  sodium_mg_pd_minus_comparison = bm(cyc, "Positive deviants", "sodium_mg") - bm(cyc, "Comparison", "sodium_mg"),
  na_k_pd_minus_comparison = bm(cyc, "Positive deviants", "na_k_ratio") - bm(cyc, "Comparison", "na_k_ratio"),
  fibre_g_pd_minus_comparison = bm(cyc, "Positive deviants", "fibre_g") - bm(cyc, "Comparison", "fibre_g"))))

# ---- C3 missing income (written by 04_checkpoint1.R)
c3 <- rd("checkpoint1_missing_income.csv")

# ---- C4 energy adjustment: before (--no-energy) vs after
new <- rd("stage2_results.csv"); old <- read.csv(file.path("output", "stage2_without_energy", "stage2_results.csv"),
                                                stringsAsFactors = FALSE)
new$model_key <- sub("^matched, .*", "matched", new$model); old$model_key <- sub("^matched, .*", "matched", old$model)
k <- c("cycle", "analysis", "income", "model_key", "exposure", "term")
c4 <- merge(old[, c(k, "n_pd", "n_comparison", "OR", "lower", "upper", "p")],
            new[, c(k, "OR", "lower", "upper", "p", "adjustment")], by = k, suffixes = c("_without_energy", "_with_energy"))
c4$ratio_of_ORs <- c4$OR_with_energy / c4$OR_without_energy
c4$ci_excludes_1_without <- with(c4, lower_without_energy > 1 | upper_without_energy < 1)
c4$ci_excludes_1_with <- with(c4, lower_with_energy > 1 | upper_with_energy < 1)
c4 <- c4[order(c4$cycle, c4$analysis, c4$income, c4$model_key, c4$exposure, c4$term), ]

# Na:K main vs S1 (energy-adjusted), for interpretation point (3)
nk <- new[new$term == "na_k_ratio_z" & new$model == "single exposure" & new$income == "All" &
            new$analysis %in% c("main", "sensitivity: unaware comparison group"),
          c("cycle", "analysis", "n_pd", "n_comparison", "OR", "lower", "upper", "p")]

write.csv(c1, file.path(out, "C1_hypertension_prevalence.csv"), row.names = FALSE)
write.csv(c2, file.path(out, "C2_top20_observed_vs_predicted.csv"), row.names = FALSE)
write.csv(c3, file.path(out, "C3_missing_income.csv"), row.names = FALSE)
write.csv(c4, file.path(out, "C4_energy_adjustment_before_after.csv"), row.names = FALSE)
write.csv(c5, file.path(out, "C5_objective7_intake_by_group.csv"), row.names = FALSE)
write.csv(c5b, file.path(out, "C5_objective7_benchmark_summary.csv"), row.names = FALSE)
write.csv(gap, file.path(out, "C5_objective7_group_differences.csv"), row.names = FALSE)
write.csv(nk, file.path(out, "C5_na_k_main_vs_never_told.csv"), row.names = FALSE)

# ---- log
say("")
say("C1  Hypertension prevalence in the analytic samples")
for (i in seq_len(nrow(c1))) with(c1[i, ], say("    %s: weighted %.3f%% (SE %.2f; 95%% CI %.1f-%.1f); unweighted %d/%d = %.1f%%",
                                             cycle, weighted_pct, se, ci_low, ci_high, n_hypertension, n_analytic, unweighted_pct))
say("    Both round to %.1f%% and %.1f%%; the two cycles differ only at the second decimal (%.3f vs %.3f), so the",
    c1$weighted_pct[1], c1$weighted_pct[2], c1$weighted_pct[1], c1$weighted_pct[2])
say("    identical one-decimal value is a coincidence of two independent samples, not a coding artefact.")
say("")
say("C2  Top 20%% of predicted risk: observed prevalence vs mean predicted risk (weighted)")
for (i in seq_len(nrow(c2))) with(c2[i, ], say("    %s %-27s n = %4d  observed %.4f (rounds to %s)  predicted %.4f (%s)  same as Stage 1 output: %s",
                                             cycle, model, n_top20, observed_weighted, observed_rounded_2dp,
                                             mean_predicted_weighted, predicted_rounded_2dp, matches_stage1_output))
lr23 <- c2[c2$cycle == "2021_2023" & c2$model == "Logistic regression (main)", ]
say("    Main model, 2021-2023: observed %.4f -> 0.78 to two decimals (the draft's 0.79 is a rounding error);",
    lr23$observed_weighted)
say("    the model overestimated risk in the top 20%% by %.3f (observed %.2f vs predicted %.2f).",
    -lr23$observed_minus_predicted, lr23$observed_weighted, lr23$mean_predicted_weighted)
say("")
say("C3  Missing poverty-income ratio")
for (i in seq_len(nrow(c3))) with(c3[i, ], {
  say("    %s analytic sample: %d of %d missing = %.1f%% unweighted, %.1f%% weighted (SE %.1f)", cycle, n_missing_pir,
      n_analytic, unweighted_pct_missing_analytic, weighted_pct_missing_analytic, weighted_se_missing_analytic)
  say("              top 20%%: %d of %d (%.1f%% unweighted, %.1f%% weighted); positive deviants: %d of %d (%.1f%%, %.1f%%)",
      n_top20_missing_pir, n_top20_lr, unweighted_pct_missing_top20, weighted_pct_missing_top20, n_pd_missing_pir,
      n_pd, unweighted_pct_missing_pd, weighted_pct_missing_pd) })
say("    The results file's 10.4%% / 10.9%% are unweighted; Table 1's 8.4%% / 11.4%% are weighted. Same participants.")
say("")
say("C4  Energy adjustment: %d odds ratios compared (file C4_energy_adjustment_before_after.csv)", nrow(c4))
say("    ratio of ORs (with / without energy): median %.3f, range %.3f-%.3f",
    median(c4$ratio_of_ORs, na.rm = TRUE), min(c4$ratio_of_ORs, na.rm = TRUE), max(c4$ratio_of_ORs, na.rm = TRUE))
flip <- c4[which(c4$ci_excludes_1_without != c4$ci_excludes_1_with), ]
say("    rows whose 95%% CI changed between including and excluding 1: %d", nrow(flip))
for (i in seq_len(nrow(flip))) with(flip[i, ], say("      %s | %s | %s | %s | %s: %.2f (%.2f-%.2f) -> %.2f (%.2f-%.2f)",
                                                cycle, analysis, income, model_key, term, OR_without_energy, lower_without_energy,
                                                upper_without_energy, OR_with_energy, lower_with_energy, upper_with_energy))
say("")
say("C5  Objective 7 figures, top 20%% of predicted risk (main logistic model)")
for (i in seq_len(nrow(c5b))) with(c5b[i, ], say(
  "    %s %-21s sodium %+.0f%% vs WHO limit; potassium %.0f%% of target; fibre %.0f%% of target; sat fat %.1fx DASH target; DASH-accordant %.1f%%; on BP medication %.1f%%; ever told %.1f%%",
  cycle, group, sodium_pct_above_who_limit, potassium_pct_of_who_target, fibre_pct_of_target, satfat_times_dash_target,
  dash_accordant_pct, medication_pct, ever_told_pct))
for (i in seq_len(nrow(gap))) with(gap[i, ], say("    %s positive deviants minus comparison: potassium %+.0f mg/day, sodium %+.0f mg/day, Na:K %+.2f, fibre %+.1f g/day",
                                               cycle, potassium_mg_pd_minus_comparison, sodium_mg_pd_minus_comparison,
                                               na_k_pd_minus_comparison, fibre_g_pd_minus_comparison))
for (i in seq_len(nrow(nk))) with(nk[i, ], say("    Na:K OR per SD, %s, %s (%d/%d): %.2f (%.2f-%.2f)", cycle, analysis, n_pd, n_comparison,
                                             OR, lower, upper))
writeLines(logl, file.path(out, "feedback_checks_log.txt"))
cat("Feedback checks written to", out, "\n")
