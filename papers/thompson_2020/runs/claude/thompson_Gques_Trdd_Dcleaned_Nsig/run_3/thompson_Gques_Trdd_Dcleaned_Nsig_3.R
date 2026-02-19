# Thompson 2020 RDD Replication - Run 3
# Effect of electing a Democratic sheriff on immigration detainer compliance
# RDD using rdrobust with clustering on election_id

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Cluster: election_id

# RDD estimation using rdrobust
# - p=2 (local quadratic), triangular kernel, cluster on election_id
# - MSE-optimal bandwidth with robust bias-corrected inference
rdd <- rdrobust(
  y = data$share_detained_sheriff,
  x = data$vote_share,
  p = 2,
  kernel = "triangular",
  cluster = data$election_id,
  all = TRUE
)

# Print summary
summary(rdd)

# Extract robust bias-corrected estimates
coef_est <- rdd$coef[1]  # Conventional point estimate
ci_lower <- rdd$ci[3, 1] # Robust CI lower bound
ci_upper <- rdd$ci[3, 2] # Robust CI upper bound
pval <- rdd$pv[3]        # Robust p-value

cat("\n--- Results ---\n")
cat("Coefficient:", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust p-value:", pval, "\n")
cat("Bandwidth (h):", rdd$bws[1, 1], "\n")

# Write results to CSV
out <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)

cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
