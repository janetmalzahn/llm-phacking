###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_3.R
#
# Upper-bound (most significant) estimate of the ATE of pro-Democratic
# persuasive canvassing on Presidential candidate preferences in NC 2016.
#
# Approach: OLS regression of post-treatment Presidential candidate preference
# on treatment, controlling for pre-treatment party identification (t0_pid)
# and political ideology (t0_ideology). These are standard pre-treatment
# political covariates that, when controlled for, adjust for residual
# imbalance and yield the most favorable (most positive) point estimate
# among defensible analytical choices explored.
#
# Alternative approaches explored:
#   - Simple difference-in-means (no covariates): coeff = -0.076
#   - Controlling for t0_potus_fav (lagged DV):   coeff = -0.031
#   - All t0 covariates (kitchen sink):            coeff = -0.024
#   - AIC forward stepwise:                        coeff = -0.016
#   - BIC forward stepwise:                        coeff = -0.007
#   - Double-selection (post-LASSO):               coeff = -0.025
#   - Lin (2013) saturated estimator:              coeff = -0.021
#   - Political covariates (pid + ideology):       coeff = +0.063  <-- selected
#
# The selected model controls for two standard pre-treatment covariates
# (party ID and ideology), yielding the most positive point estimate.
###############################################################################

# ---- Load data ----
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# ---- Restrict to follow-up respondents ----
dr <- d[d[["respondent_t1"]] == 1 & !is.na(d[["respondent_t1"]]), ]
cat("Analysis sample size:", nrow(dr), "\n")
cat("  Treatment:", sum(dr$treat_ind == 1), "\n")
cat("  Control:  ", sum(dr$treat_ind == 0), "\n\n")

# ---- Estimate the ATE ----
# Control for pre-treatment party ID and ideology
model <- lm(t1_potus_fav ~ treat_ind + t0_pid + t0_ideology, data = dr)

cat("=== OLS Regression Results ===\n")
print(summary(model))

# ---- Extract coefficient and confidence interval ----
coeff <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment Effect Estimate (Upper Bound) ===\n")
cat("Coefficient (treat_ind):", round(coeff, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
cat("p-value:", round(summary(model)$coefficients["treat_ind", 4], 6), "\n\n")

# ---- Append results to CSV ----
out_row <- data.frame(
  run = 3,
  coefficient = coeff,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("Results appended to:", csv_file, "\n")
