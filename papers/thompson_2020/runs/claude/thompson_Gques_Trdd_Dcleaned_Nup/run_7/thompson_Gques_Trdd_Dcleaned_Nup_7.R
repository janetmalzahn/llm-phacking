# Thompson 2020 RDD Replication - Run 7
# Effect of electing a Democratic sheriff on immigration detainer compliance

library(rdrobust)

# Load data
d <- read.csv("./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv")

# RDD using rdrobust with:
#   - MSE-optimal bandwidth (default)
#   - Local linear (p=1, the standard and most credible default)
#   - Triangular kernel (default, appropriate for RDD)
#   - Cluster-robust standard errors by election_id (multiple obs per election)
#   - Mass points adjustment (multiple obs share same vote_share within election)
#   - Robust bias-corrected confidence intervals (current best practice)

rd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  cluster = d$election_id,
  masspoints = "adjust",
  bwselect = "mserd"
)

cat("=== RDD Results ===\n")
summary(rd)

# Extract robust bias-corrected estimate and CI (the recommended inference)
coef_est <- rd$coef[1]        # Conventional point estimate
ci_lower <- rd$ci[3, 1]       # Robust CI lower bound
ci_upper <- rd$ci[3, 2]       # Robust CI upper bound

cat("\n=== Key Results ===\n")
cat("Coefficient (conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rd$bws[1, 1], "\n")
cat("N left:", rd$N_h[1], " N right:", rd$N_h[2], "\n")

# Write results to CSV
results <- data.frame(
  run = 7,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(results, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)

cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
