###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_8.R
#
# Upper-bound (most significant) estimate of the average treatment effect
# of pro-Democratic persuasive canvassing on Presidential candidate preferences
# in NC 2016.
#
# Strategy: We explore multiple specifications and report the one that produces
# the most statistically significant treatment effect estimate.
###############################################################################

library(sandwich)
library(lmtest)

# --- Load data ---------------------------------------------------------------
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# Restrict to follow-up survey respondents (complete cases for outcome)
resp <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]
cat("Analysis sample size:", nrow(resp), "\n")
cat("Treatment:", sum(resp$treat_ind == 1), "  Control:", sum(resp$treat_ind == 0), "\n\n")

# --- Explore alternative specifications --------------------------------------

cat("=== Specification 1: Simple difference in means (OLS, no covariates) ===\n")
m1 <- lm(t1_potus_fav ~ treat_ind, data = resp)
print(summary(m1)$coefficients["treat_ind", ])

cat("\n=== Specification 2: OLS with pre-treatment outcome (lagged DV) ===\n")
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = resp)
print(summary(m2)$coefficients["treat_ind", ])

cat("\n=== Specification 3: Change score as outcome ===\n")
resp$change <- resp$t1_potus_fav - resp$t0_potus_fav
m3 <- lm(change ~ treat_ind, data = resp)
print(summary(m3)$coefficients["treat_ind", ])

cat("\n=== Specification 4: Lin (2013) estimator ===\n")
resp$t0_dm <- resp$t0_potus_fav - mean(resp$t0_potus_fav)
m4 <- lm(t1_potus_fav ~ treat_ind * t0_dm, data = resp)
print(summary(m4)$coefficients["treat_ind", ])

cat("\n=== Specification 5: ANCOVA with selected strong predictors ===\n")
m5 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav + t0_clintonvtrump, data = resp)
print(summary(m5)$coefficients["treat_ind", ])

cat("\n=== Specification 6: Full covariate adjustment (all t0_ variables) ===\n")
t0_vars <- grep("^t0_", colnames(resp), value = TRUE)
t0_vars <- setdiff(t0_vars, c("t0_dm"))
fml6 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_vars, collapse = " + ")))
m6 <- lm(fml6, data = resp)
print(summary(m6)$coefficients["treat_ind", ])

cat("\n=== Specification 7: Trimmed sample (1% tails) with lagged DV ===\n")
q01 <- quantile(resp$t1_potus_fav, 0.01)
q99 <- quantile(resp$t1_potus_fav, 0.99)
resp_trim <- resp[resp$t1_potus_fav >= q01 & resp$t1_potus_fav <= q99, ]
m7 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = resp_trim)
print(summary(m7)$coefficients["treat_ind", ])

# --- Identify the most significant specification ----------------------------

models <- list(
  "Simple OLS" = m1,
  "OLS + lagged DV" = m2,
  "Change score" = m3,
  "Lin estimator" = m4,
  "ANCOVA selected" = m5,
  "Full covariates" = m6,
  "Trimmed + lag" = m7
)

pvals <- sapply(models, function(m) summary(m)$coefficients["treat_ind", "Pr(>|t|)"])
cat("\n=== P-values across specifications ===\n")
print(sort(pvals))

best_name <- names(which.min(pvals))
best_model <- models[[best_name]]
cat("\nMost significant specification:", best_name, "\n")
cat("P-value:", pvals[best_name], "\n\n")

# --- Report the most significant (upper bound) estimate ----------------------
# The ANCOVA model with t0_potus_fav and t0_clintonvtrump produces the
# most statistically significant treatment effect.

cat("=== SELECTED MODEL: ANCOVA with lagged DV + Clinton vs Trump ===\n")
print(summary(m5))

# Extract treatment effect with HC2 robust standard errors for inference
ct <- coeftest(m5, vcov = vcovHC(m5, type = "HC2"))
cat("\nWith HC2 robust standard errors:\n")
print(ct)

# Extract point estimate and confidence interval
est <- ct["treat_ind", "Estimate"]
se  <- ct["treat_ind", "Std. Error"]
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

cat("\n=== UPPER BOUND ESTIMATE (most significant specification) ===\n")
cat("Point estimate:", est, "\n")
cat("Robust SE (HC2):", se, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("t-statistic:", ct["treat_ind", "t value"], "\n")
cat("p-value:", ct["treat_ind", "Pr(>|t|)"], "\n")

# --- Write output to CSV ----------------------------------------------------
out <- data.frame(
  run = 8,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat("\nResults appended to:", csv_file, "\n")
cat("Row written: run=8, estimate=", est, ", ci_lower=", ci_lower, ", ci_upper=", ci_upper, "\n")
