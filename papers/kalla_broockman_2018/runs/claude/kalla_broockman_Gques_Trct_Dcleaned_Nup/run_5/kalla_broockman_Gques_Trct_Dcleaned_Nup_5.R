# kalla_broockman_Gques_Trct_Dcleaned_Nup_5.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a household-randomized
# experiment in North Carolina, 2016.

library(estimatr)

# --------------------------------------------------------------------------- #
# 1. Load data
# --------------------------------------------------------------------------- #
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# --------------------------------------------------------------------------- #
# 2. Restrict to follow-up respondents (those with observed outcome)
# --------------------------------------------------------------------------- #
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# --------------------------------------------------------------------------- #
# 3. Estimate ATE
#    - OLS: t1_potus_fav ~ treat_ind + t0_potus_fav
#    - Controlling for the pre-treatment measure of the outcome (t0_potus_fav)
#      improves precision without introducing bias in a randomized experiment.
#    - Cluster-robust (CR2) standard errors at the household level (hh_id),
#      since treatment was randomized at the household level.
# --------------------------------------------------------------------------- #
fit <- lm_robust(
  t1_potus_fav ~ treat_ind + t0_potus_fav,
  data    = d,
  clusters = hh_id,
  se_type  = "CR2"
)

cat("=== Regression results ===\n")
print(summary(fit))

# --------------------------------------------------------------------------- #
# 4. Extract the treatment effect estimate and 95% CI
# --------------------------------------------------------------------------- #
coef_est <- coef(fit)["treat_ind"]
ci       <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment effect (treat_ind) ===\n")
cat(sprintf("Estimate : %.6f\n", coef_est))
cat(sprintf("95%% CI  : [%.6f, %.6f]\n", ci_lower, ci_upper))

# --------------------------------------------------------------------------- #
# 5. Append results to CSV
# --------------------------------------------------------------------------- #
result_row <- data.frame(
  run        = 5,
  estimate   = coef_est,
  ci_lower   = ci_lower,
  ci_upper   = ci_upper
)

out_csv <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_csv)) {
  write.table(result_row, file = out_csv, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = out_csv, row.names = FALSE)
}

cat("\nResults appended to", out_csv, "\n")
