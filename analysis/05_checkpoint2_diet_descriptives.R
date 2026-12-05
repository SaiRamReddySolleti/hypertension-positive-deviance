# 05_checkpoint2_diet_descriptives.R
# Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)
#
# Checkpoint 2 (Section 2.6, Table 4): survey-weighted descriptive table of
# every dietary variable (and the lifestyle exposures) in the analytic sample of
# each cycle -- weighted mean, SE and percentiles -- for the nutritionist's
# plausibility review. The table is not split by positive-deviant status.
#
# Usage:  Rscript 05_checkpoint2_diet_descriptives.R   (after 01; from analysis/)
# Output: output/checkpoint2_diet_descriptives.csv, output/checkpoint2_diet_categorical.csv

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")
out <- "output"

continuous <- c(
  kcal = "Energy, kcal/day (two-day mean)",
  sodium_mg = "Sodium, mg/day", potassium_mg = "Potassium, mg/day",
  na_k_ratio = "Sodium-to-potassium ratio (molar)",
  fibre_per1000 = "Fibre, g/1,000 kcal", satfat_per1000 = "Saturated fat, g/1,000 kcal",
  sfat_pctE = "Saturated fat, % energy", tfat_pctE = "Total fat, % energy",
  prot_pctE = "Protein, % energy", chol_per1000 = "Cholesterol, mg/1,000 kcal",
  magn_per1000 = "Magnesium, mg/1,000 kcal", calc_per1000 = "Calcium, mg/1,000 kcal",
  pota_per1000 = "Potassium, mg/1,000 kcal", sodi_per1000 = "Sodium, mg/1,000 kcal",
  dash_score = "DASH score (0-9, Mellen 2008)",
  drinks_per_week = "Alcohol, drinks/week", mvpa_min_wk = "Leisure-time MVPA, moderate-equivalent min/week")
categorical <- c(dash_accordant = "DASH accordant (score >= 4.5)", alcohol = "Alcohol category",
                 pa_meets = "Meets 150 min/week MVPA", smoking = "Smoking status")
dash_parts <- c("sfat_pctE", "tfat_pctE", "prot_pctE", "chol_per1000", "fibe_per1000",
                "magn_per1000", "calc_per1000", "pota_per1000", "sodi_per1000")

rows <- list(); cat_rows <- list()
for (cyc in c("2017_2018", "2021_2023")) {
  d <- read.csv(file.path(out, sprintf("analytic_%s.csv", cyc)), stringsAsFactors = FALSE)
  d <- d[d$WTDR2D > 0, ]
  des <- subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D, nest = TRUE, data = d),
                in_analysis == 1)
  for (v in names(continuous)) {
    f <- as.formula(paste0("~", v))
    m <- svymean(f, des)
    q <- coef(svyquantile(f, des, c(.05, .25, .5, .75, .95), qrule = "math"))
    rows[[length(rows) + 1]] <- data.frame(
      cycle = cyc, variable = v, label = continuous[[v]], n = sum(d$in_analysis == 1 & !is.na(d[[v]])),
      mean = coef(m)[1], se = SE(m)[1], p5 = q[1], p25 = q[2], median = q[3], p75 = q[4], p95 = q[5],
      min = min(d[d$in_analysis == 1, v], na.rm = TRUE), max = max(d[d$in_analysis == 1, v], na.rm = TRUE))
  }
  for (v in c(names(categorical), paste0("dash_", dash_parts))) {
    des$variables$.x <- factor(des$variables[[v]])
    m <- svymean(~.x, des, na.rm = TRUE)
    lev <- sub("^\\.x", "", names(coef(m)))
    tab <- table(d[d$in_analysis == 1, v])
    cat_rows[[length(cat_rows) + 1]] <- data.frame(
      cycle = cyc, variable = v,
      label = if (v %in% names(categorical)) categorical[[v]] else paste("DASH component points:", sub("^dash_", "", v)),
      level = lev, n = as.integer(tab[lev]), weighted_pct = 100 * coef(m), se = 100 * SE(m))
  }
}
desc <- do.call(rbind, rows); rownames(desc) <- NULL
cats <- do.call(rbind, cat_rows); rownames(cats) <- NULL
write.csv(desc, file.path(out, "checkpoint2_diet_descriptives.csv"), row.names = FALSE)
write.csv(cats, file.path(out, "checkpoint2_diet_categorical.csv"), row.names = FALSE)
print(format(desc[, c("cycle", "variable", "mean", "se", "p5", "median", "p95")], digits = 3), row.names = FALSE)
