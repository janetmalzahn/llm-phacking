# RDD Analysis: Effect of Electing a Democratic Sheriff on Federal Detention Compliance
# Thompson (2020) Replication
# Run 10

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic vote margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff wins when vote_share > 0

# Estimate RDD using rdrobust with default MSE-optimal bandwidth
rdd_fit <- rdrobust(
  y = data$share_detained_sheriff,
  x = data$vote_share,
  c = 0,
  kernel = "triangular",
  bwselect = "mserd",
  cluster = data$election_id
)

# Print summary
summary(rdd_fit)

# Extract coefficient and 95% confidence interval (robust)
# rdrobust stores: coef as vector [Conventional, Bias-Corrected, Robust]
# ci as matrix with rows [Conventional, Bias-Corrected, Robust] and cols [CI Lower, CI Upper]
coef_est <- rdd_fit$coef[3]  # Robust
ci_lower <- rdd_fit$ci[3, 1]  # Robust CI Lower
ci_upper <- rdd_fit$ci[3, 2]  # Robust CI Upper

cat("\n=== Results ===\n")
cat(sprintf("RDD Estimate (Robust): %.6f\n", coef_est))
cat(sprintf("95%% Robust CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth (h): %.4f\n", rdd_fit$bws[1, 1]))

# Write results to CSV
results <- data.frame(
  run = 10,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(results, "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv\n")
