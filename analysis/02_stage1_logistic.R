# 02_stage1_logistic.R
# Identifying Positive Deviance in Hypertension Risk (TECH 646, Group 1)
#
# Stage 1 main model (Section 2.7): survey-weighted logistic regression of
# hypertension on age, sex, race/ethnicity (RIDRETH3) and BMI, fitted on
# NHANES 2017-2018 and applied unchanged to August 2021-August 2023.
#   * Age and BMI: restricted cubic splines, 3 knots (Harrell 10th/50th/90th
#     percentiles of the 2017-2018 analytic sample); knots are frozen and reused.
#   * Design: WTDR2D, SDMVSTRA, SDMVPSU; the analytic sample is a domain of the
#     full-file design (subset(), not row deletion); Taylor linearisation.
#   * Intervals use the design degrees of freedom, degf(design) (Section 2.8).
#
# Usage:  Rscript 02_stage1_logistic.R      (run from analysis/)
# Input:  output/analytic_2017_2018.csv, output/analytic_2021_2023.csv
# Output: output/stage1_lr_coefficients.csv, output/stage1_lr_odds_ratios.csv,
#         output/stage1_lr_knots.csv, output/pred_lr.csv

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")

out <- "output"
dev <- read.csv(file.path(out, "analytic_2017_2018.csv"), stringsAsFactors = FALSE)
val <- read.csv(file.path(out, "analytic_2021_2023.csv"), stringsAsFactors = FALSE)

race_levels <- c("NH White", "Mexican American", "Other Hispanic", "NH Black", "NH Asian", "Other/multiracial")

# Harrell restricted cubic spline, 3 knots -> one non-linear term (norm = 2, as Hmisc::rcspline.eval)
rcs3 <- function(x, k) {
  p3 <- function(u) pmax(u, 0)^3
  (p3(x - k[1]) - p3(x - k[2]) * (k[3] - k[1]) / (k[3] - k[2]) +
     p3(x - k[3]) * (k[2] - k[1]) / (k[3] - k[2])) / (k[3] - k[1])^2
}

an_dev <- dev$in_analysis == 1
knots <- list(age = unname(quantile(dev$age[an_dev], c(.10, .50, .90), type = 7)),
              bmi = unname(quantile(dev$bmi[an_dev], c(.10, .50, .90), type = 7)))

prep <- function(d) {
  d$age_nl <- ifelse(is.na(d$age), NA, rcs3(d$age, knots$age))
  d$bmi_nl <- ifelse(is.na(d$bmi), NA, rcs3(d$bmi, knots$bmi))
  d$race <- factor(d$race, levels = race_levels)
  d$sex <- factor(ifelse(d$female == 1, "Female", "Male"), levels = c("Male", "Female"))
  d
}
dev <- prep(dev); val <- prep(val)

make_design <- function(d) {
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTDR2D, nest = TRUE,
                   data = d[d$WTDR2D > 0, ])           # participants with a two-day weight
  subset(des, in_analysis == 1)                      # analytic sample as a domain
}
des_dev <- make_design(dev)
des_val <- make_design(val)
ddf <- degf(des_dev)
cat("Design df (2017-2018):", ddf, " (2021-2023):", degf(des_val), "\n")

fml <- htn ~ age + age_nl + bmi + bmi_nl + sex + race
fit <- svyglm(fml, design = des_dev, family = quasibinomial())

# ---- coefficients and odds ratios (design df)
b <- coef(fit); se <- SE(fit); tq <- qt(0.975, ddf)
coefs <- data.frame(term = names(b), estimate = b, se = se,
                    t = b / se, p = 2 * pt(-abs(b / se), ddf), row.names = NULL)
write.csv(coefs, file.path(out, "stage1_lr_coefficients.csv"), row.names = FALSE)

# Odds ratios: categorical terms directly; age and BMI as clinically readable contrasts
contrast_or <- function(var, from, to) {
  nl <- paste0(var, "_nl"); k <- knots[[var]]
  L <- setNames(rep(0, length(b)), names(b))
  L[var] <- to - from
  L[nl] <- rcs3(to, k) - rcs3(from, k)
  est <- sum(L * b); s <- sqrt(drop(t(L) %*% vcov(fit) %*% L))
  data.frame(term = sprintf("%s %g vs %g", var, to, from), OR = exp(est),
             lower = exp(est - tq * s), upper = exp(est + tq * s), p = 2 * pt(-abs(est / s), ddf))
}
cat_terms <- grep("^(sex|race)", names(b), value = TRUE)
ors <- rbind(
  contrast_or("age", 40, 60), contrast_or("age", 60, 75),
  contrast_or("bmi", 25, 30), contrast_or("bmi", 30, 35),
  data.frame(term = cat_terms, OR = exp(b[cat_terms]),
             lower = exp(b[cat_terms] - tq * se[cat_terms]),
             upper = exp(b[cat_terms] + tq * se[cat_terms]),
             p = 2 * pt(-abs(b[cat_terms] / se[cat_terms]), ddf), row.names = NULL))
# Joint Wald tests for each predictor
wald <- sapply(list(age = ~age + age_nl, bmi = ~bmi + bmi_nl, sex = ~sex, race = ~race),
               function(f) regTermTest(fit, f, df = ddf)$p)
write.csv(ors, file.path(out, "stage1_lr_odds_ratios.csv"), row.names = FALSE)
write.csv(data.frame(predictor = names(wald), joint_wald_p = wald),
          file.path(out, "stage1_lr_wald_tests.csv"), row.names = FALSE)
write.csv(data.frame(variable = rep(c("age", "bmi"), each = 3), knot = rep(1:3, 2),
                     value = c(knots$age, knots$bmi)),
          file.path(out, "stage1_lr_knots.csv"), row.names = FALSE)

# ---- predictions: development fit applied unchanged to both cycles
pred <- function(d) {
  X <- model.matrix(~ age + age_nl + bmi + bmi_nl + sex + race, data = d, na.action = na.pass)
  plogis(drop(X %*% b))
}
keep_dev <- dev$in_analysis == 1; keep_val <- val$in_analysis == 1
pr <- rbind(data.frame(cycle = "2017_2018", SEQN = dev$SEQN[keep_dev], p_lr = pred(dev[keep_dev, ])),
            data.frame(cycle = "2021_2023", SEQN = val$SEQN[keep_val], p_lr = pred(val[keep_val, ])))
# sanity check: matches predict() on the development design
chk <- predict(fit, newdata = dev[keep_dev, ], type = "response")
stopifnot(max(abs(as.numeric(chk) - pr$p_lr[pr$cycle == "2017_2018"])) < 1e-10)
write.csv(pr, file.path(out, "pred_lr.csv"), row.names = FALSE)

cat("\nStage 1 logistic model (2017-2018), odds ratios:\n")
print(format(ors[, 1:5], digits = 3), row.names = FALSE)
cat("\nJoint Wald p-values:\n"); print(signif(wald, 3))
cat("\nKnots - age:", round(knots$age, 1), " BMI:", round(knots$bmi, 1), "\n")
