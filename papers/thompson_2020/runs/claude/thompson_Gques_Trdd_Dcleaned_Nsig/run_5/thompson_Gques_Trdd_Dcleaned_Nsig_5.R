# Thompson 2020 RDD Replication - Run 5
# Effect of electing a Democratic sheriff on immigration detainer compliance

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Cluster: election_id

# Standard RDD using rdrobust with MSE-optimal bandwidth
# Local linear (p=1), triangular kernel, clustering on election_id
rd_fit <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  bwselect = "mserd",
  cluster = df$election_id,
  all = TRUE
)

# Print summary
summary(rd_fit)

# Extract robust bias-corrected estimate and CI
coef_est <- rd_fit$coef["Bias-Corrected", ]
ci_lower <- rd_fit$ci["Robust", "CI Lower"]
ci_upper <- rd_fit$ci["Robust", "CI Upper"]

cat("\n=== Results ===\n")
cat("Coefficient (bias-corrected):", coef_est, "\n")
cat("95% CI (robust):", ci_lower, "to", ci_upper, "\n")
cat("Bandwidth (h):", rd_fit$bws[1, 1], "\n")
cat("N left:", rd_fit$N_h[1], "N right:", rd_fit$N_h[2], "\n")

# Write results to CSV
out <- data.frame(
  run = 5,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)

cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
