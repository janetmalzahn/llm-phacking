## thompson_Gques_Trdd_Dcleaned_Nsig_2.R
## RDD: Effect of electing a Democratic sheriff on immigration detainer compliance
## Running variable: vote_share (centered at 0)
## Outcome: share_detained_sheriff
## Cluster: election_id

library(rdrobust)

# Load data
d <- read.csv("./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv")

# Run RDD using rdrobust with clustering on election_id
# Use MSE-optimal bandwidth, triangular kernel, local-linear (p=1)
rd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  kernel = "triangular",
  p = 1,
  cluster = d$election_id,
  all = TRUE
)

cat("=== RDD Results ===\n")
summary(rd)

# Extract conventional estimate and robust confidence interval
coef_est <- rd$coef[1]  # conventional estimate
ci_lower <- rd$ci[3, 1]  # robust CI lower
ci_upper <- rd$ci[3, 2]  # robust CI upper

cat("\nCoefficient:", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust p-value:", rd$pv[3], "\n")

# Write results to CSV
out <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
