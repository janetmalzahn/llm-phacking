# thompson_Gdir_Trdd_Dcleaned_Nsig_8.R
# Regression Discontinuity Design: Effect of electing a Democratic sheriff
# on compliance with federal detention requests.

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic vote margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Cutoff: 0 (positive = Democrat wins)

Y <- data$share_detained_sheriff
X <- data$vote_share

# Estimate RDD using rdrobust with default (MSE-optimal) bandwidth selection
rd_fit <- rdrobust(y = Y, x = X, c = 0)

# Extract results
summary(rd_fit)

# Get coefficient (conventional estimate) and confidence interval (robust)
coef_est <- rd_fit$coef[1]  # Conventional estimate
ci_lower <- rd_fit$ci[3, 1]  # Robust CI lower
ci_upper <- rd_fit$ci[3, 2]  # Robust CI upper

cat("\n=== RDD Results ===\n")
cat(sprintf("Coefficient (conventional): %.6f\n", coef_est))
cat(sprintf("Robust 95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Robust p-value: %.6f\n", rd_fit$pv[3]))

# Write results to CSV
results <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(results, "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)

cat("\nResults written to thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv\n")
