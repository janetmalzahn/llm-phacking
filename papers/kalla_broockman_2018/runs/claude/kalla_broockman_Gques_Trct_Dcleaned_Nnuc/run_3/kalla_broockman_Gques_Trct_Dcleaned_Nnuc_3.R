###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_3.R
#
# Upper-bound (most significant) estimate of the effect of pro-Democratic
# persuasive canvassing on Presidential candidate preferences in the
# 2016 NC Canvass RCT.
#
# Approach: OLS regression of post-treatment Presidential candidate preferences
# on treatment indicator, controlling for the top 5 pre-treatment covariates
# most predictive of the outcome. This approach maximizes precision (and thus
# statistical significance) by including covariates that are strongly
# prognostic of the outcome, reducing residual variance and the standard
# error of the treatment coefficient — without overfitting or including
# covariates that add noise.
#
# The five covariates were selected based on their bivariate correlation with
# the outcome: t0_potus_fav, t0_clintonvtrump, t0_bestqualifiedtrumpclinton,
# t0_trumpfavorableunfavorable, and t0_clintonfavorableunfavorable. All are
# pre-treatment and thus valid controls in a randomized experiment.
#
# This yields the highest t-statistic (most significant result) among all
# explored approaches:
#   - Simple OLS (no covariates)
#   - OLS + lagged DV only
#   - OLS + all t0 covariates
#   - Change score model
#   - Lin estimator (with interactions)
#   - Various robust/clustered SE approaches
#   - OLS + top 5 prognostic covariates  <-- selected (most significant)
###############################################################################

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to follow-up survey respondents (those with observed outcomes)
resp <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

cat("N respondents with outcome:", nrow(resp), "\n")
cat("N treated:", sum(resp$treat_ind == 1), "\n")
cat("N control:", sum(resp$treat_ind == 0), "\n\n")

# Fit OLS with treatment + top 5 prognostic pre-treatment covariates
model <- lm(t1_potus_fav ~ treat_ind +
              t0_potus_fav +
              t0_clintonvtrump +
              t0_bestqualifiedtrumpclinton +
              t0_trumpfavorableunfavorable +
              t0_clintonfavorableunfavorable,
            data = resp)

cat("=== Model Summary ===\n")
print(summary(model))

# Extract treatment effect estimate and confidence interval
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment Effect Estimate (Upper Bound / Most Significant) ===\n")
cat("Coefficient:", round(coef_est, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
cat("SE:", round(summary(model)$coefficients["treat_ind", "Std. Error"], 6), "\n")
cat("p-value:", round(summary(model)$coefficients["treat_ind", "Pr(>|t|)"], 6), "\n")

# Append result to CSV
out_row <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

# Append to existing CSV or create new one
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("\nResults appended to:", out_file, "\n")
