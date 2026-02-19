###############################################################################
# Thompson (2020) RDD Replication: Effect of Democratic Sheriff on Detainer Compliance
# Run 2
###############################################################################

library(rdrobust)

# Load data
d <- read.csv("./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Cluster: election_id (mass points - multiple obs per election)

###############################################################################
# Main RDD estimation using rdrobust
# - MSE-optimal bandwidth (default)
# - Local linear regression (p = 1, the standard default)
# - Triangular kernel (default)
# - Cluster-robust standard errors at election level
# - Robust bias-corrected inference (default)
###############################################################################

rdd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  cluster = d$election_id,
  masspoints = "adjust",
  all = TRUE
)

cat("=== RDD Summary ===\n")
summary(rdd)

# Extract results: conventional point estimate with robust bias-corrected CI
coef_est  <- rdd$coef["Conventional", 1]
ci_lower  <- rdd$ci["Robust", "CI Lower"]
ci_upper  <- rdd$ci["Robust", "CI Upper"]

cat("\n=== Key Results ===\n")
cat("Conventional estimate:", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rdd$bws["h", "left"], "(left),", rdd$bws["h", "right"], "(right)\n")
cat("Effective N: left =", rdd$N_h[1], ", right =", rdd$N_h[2], "\n")

###############################################################################
# Write results to CSV
###############################################################################

result <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(result, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)

cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
