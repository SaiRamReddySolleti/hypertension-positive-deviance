# 04_checkpoint1.R
# Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)
#
# Checkpoint 1 (Table 4): analytic sample size per cycle, and the
# number of positive deviants and comparison participants in the top 20% risk
# group, overall and by income level -- design-based, with the R survey package.
# Also the design-based calibration intercept/slope and Brier score with 95% CIs
# for the three Stage 1 models, and the missing-income counts (Section 2.9).
#
# Top 20%: participants whose predicted risk is above the survey-weighted 80th
# percentile (svyquantile, qrule = "math") of their own cycle. In 2021-2023 the
# 2017-2018 cut-off is also applied directly as a check (Section 2.11).
#
# Usage:  Rscript 04_checkpoint1.R     (after 01-03; run from analysis/)

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")
out <- "output"

preds <- read.csv(file.path(out, "stage1_predictions.csv"), stringsAsFactors = FALSE)
flow  <- read.csv(file.path(out, "flow_counts.csv"), stringsAsFactors = FALSE)
models <- c(lr = "Logistic regression (main)", ebm = "EBM", xgb = "XGBoost")

load_cycle <- function(cyc) {
  d <- read.csv(file.path(out, sprintf("analytic_%s.csv", cyc)), stringsAsFactors = FALSE)
  p <- preds[preds$cycle == cyc, c("SEQN", "p_lr", "p_ebm", "p_xgb")]
  d <- merge(d, p, by = "SEQN", all.x = TRUE)
  d[d$WTDR2D > 0, ]
}
dsn <- function(d) subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D,
                                    nest = TRUE, data = d), in_analysis == 1)

cuts <- list(); count_rows <- list(); cal_rows <- list(); miss_rows <- list()
for (cyc in c("2017_2018", "2021_2023")) {
  d <- load_cycle(cyc)
  des <- dsn(d)
  ddf <- degf(des); tq <- qt(.975, ddf)
  for (m in names(models)) {
    pv <- paste0("p_", m)
    cut <- as.numeric(coef(svyquantile(as.formula(paste0("~", pv)), des, 0.8, qrule = "math")))
    cuts[[paste(cyc, m)]] <- data.frame(cycle = cyc, model = models[[m]], cutoff_svyquantile = cut)
    top <- paste0("top_", m)
    d[[top]] <- as.integer(!is.na(d[[pv]]) & d[[pv]] > cut)
    if (cyc == "2021_2023") {
      dc <- cuts[[paste("2017_2018", m)]]$cutoff_svyquantile
      d[[paste0(top, "_devcut")]] <- as.integer(!is.na(d[[pv]]) & d[[pv]] > dc)
    }
  }
  d$pd_status <- ifelse(d$htn == 0, "Positive deviant", "Comparison")
  des <- dsn(d)

  # counts: overall and by income, unweighted n and weighted % positive deviants
  for (m in names(models)) {
    for (var in c(paste0("top_", m), if (cyc == "2021_2023") paste0("top_", m, "_devcut"))) {
      label <- if (grepl("devcut", var)) paste(models[[m]], "- 2017-18 cut-off") else models[[m]]
      for (inc in c("All", "PIR<1.3", "PIR>=1.3", "Missing")) {
        cond <- d$in_analysis == 1 & d[[var]] == 1 & (inc == "All" | d$income == inc)
        v <- des$variables                             # analytic-sample rows of the domain design
        des$variables$sel <- as.integer(v[[var]] == 1 & (inc == "All" | v$income == inc))
        sub <- subset(des, sel == 1)
        n_pd <- sum(cond & d$htn == 0); n_cmp <- sum(cond & d$htn == 1)
        est <- if (n_pd + n_cmp > 1) svymean(~I(htn == 0), sub) else NA
        pct <- if (n_pd + n_cmp > 1) 100 * coef(est)[2] else NA
        se  <- if (n_pd + n_cmp > 1) 100 * SE(est)[2] else NA
        count_rows[[length(count_rows) + 1]] <- data.frame(
          cycle = cyc, model = label, income = inc, n_top20 = n_pd + n_cmp,
          n_positive_deviants = n_pd, n_comparison = n_cmp,
          weighted_pct_pd = pct, ci_low = pct - tq * se, ci_high = pct + tq * se)
      }
    }
  }

  # design-based calibration and Brier score, all three models
  for (m in names(models)) {
    pv <- paste0("p_", m)
    d$lp <- qlogis(pmin(pmax(d[[pv]], 1e-8), 1 - 1e-8)); d$sq <- (d$htn - d[[pv]])^2
    des <- dsn(d)
    f_int <- svyglm(htn ~ 1 + offset(lp), design = des, family = quasibinomial())
    f_slp <- svyglm(htn ~ lp, design = des, family = quasibinomial())
    br <- svymean(~sq, des)
    row <- function(metric, est, se) data.frame(cycle = cyc, model = models[[m]], metric = metric,
                                                estimate = est, ci_low = est - tq * se, ci_high = est + tq * se)
    cal_rows[[length(cal_rows) + 1]] <- rbind(
      row("calibration intercept", coef(f_int)[1], SE(f_int)[1]),
      row("calibration slope", coef(f_slp)[2], SE(f_slp)[2]),
      row("Brier score", coef(br)[1], SE(br)[1]))
  }

  # missing poverty-income ratio (Section 2.9). Unweighted % = n missing / n; weighted % = survey-weighted
  # share (WTDR2D) -- the two differ, so both are written and labelled (nutritionist, 5 Nov 2026)
  an <- d[d$in_analysis == 1, ]
  des <- dsn(d)
  wpct <- function(sel_expr) {
    des$variables$sel <- as.integer(eval(sel_expr, des$variables))
    sub <- subset(des, sel == 1)
    est <- svymean(~I(income == "Missing"), sub)
    c(100 * coef(est)[2], 100 * SE(est)[2])
  }
  groups <- list(analytic = quote(rep(TRUE, length(income))), top20 = quote(top_lr == 1),
                 pd = quote(top_lr == 1 & htn == 0), cmp = quote(top_lr == 1 & htn == 1))
  w <- lapply(groups, wpct)
  n_of <- function(g) { s <- eval(groups[[g]], an); c(sum(s), sum(s & an$income == "Missing")) }
  miss_rows[[cyc]] <- data.frame(
    cycle = cyc, n_analytic = nrow(an), n_missing_pir = sum(an$income == "Missing"),
    n_top20_lr = sum(an$top_lr == 1), n_top20_missing_pir = sum(an$top_lr == 1 & an$income == "Missing"),
    unweighted_pct_missing_analytic = 100 * mean(an$income == "Missing"),
    weighted_pct_missing_analytic = w$analytic[1], weighted_se_missing_analytic = w$analytic[2],
    unweighted_pct_missing_top20 = 100 * n_of("top20")[2] / n_of("top20")[1],
    weighted_pct_missing_top20 = w$top20[1],
    n_pd = n_of("pd")[1], n_pd_missing_pir = n_of("pd")[2],
    unweighted_pct_missing_pd = 100 * n_of("pd")[2] / n_of("pd")[1], weighted_pct_missing_pd = w$pd[1],
    n_cmp = n_of("cmp")[1], n_cmp_missing_pir = n_of("cmp")[2],
    unweighted_pct_missing_cmp = 100 * n_of("cmp")[2] / n_of("cmp")[1], weighted_pct_missing_cmp = w$cmp[1])
}

counts <- do.call(rbind, count_rows)
cal <- do.call(rbind, cal_rows); rownames(cal) <- NULL
cutoffs <- do.call(rbind, cuts); rownames(cutoffs) <- NULL
miss <- do.call(rbind, miss_rows); rownames(miss) <- NULL
sizes <- reshape(flow[, c("cycle", "step", "criterion", "n_remaining")], idvar = c("step", "criterion"),
                 timevar = "cycle", direction = "wide")

write.csv(counts, file.path(out, "checkpoint1_top20_counts.csv"), row.names = FALSE)
write.csv(cal, file.path(out, "stage1_calibration_design_based.csv"), row.names = FALSE)
write.csv(cutoffs, file.path(out, "stage1_cutoffs_svyquantile.csv"), row.names = FALSE)
write.csv(miss, file.path(out, "checkpoint1_missing_income.csv"), row.names = FALSE)
write.csv(sizes, file.path(out, "checkpoint1_sample_flow.csv"), row.names = FALSE)

cat("\nParticipant flow\n"); print(sizes, row.names = FALSE)
cat("\nTop-20% cut-offs (svyquantile)\n"); print(cutoffs, row.names = FALSE, digits = 4)
cat("\nCheckpoint 1 counts (main model)\n")
print(format(counts[counts$model %in% c(models[["lr"]], paste(models[["lr"]], "- 2017-18 cut-off")), ],
             digits = 3), row.names = FALSE)
cat("\nMissing income\n"); print(miss, row.names = FALSE)
