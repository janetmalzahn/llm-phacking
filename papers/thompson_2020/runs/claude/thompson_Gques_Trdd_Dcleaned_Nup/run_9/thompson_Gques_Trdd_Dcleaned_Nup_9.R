## Thompson (2020) RDD Replication - Run 9
## Effect of electing a Democratic sheriff on immigration detainer compliance
## Uses rdrobust with MSE-optimal bandwidth, local linear, clustering by election

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Cluster: election_id

# Main RDD estimation using rdrobust
# - Local linear (p = 1): standard for sharp RDD
# - Triangular kernel: default, gives more weight to obs near cutoff
# - MSE-optimal bandwidth: data-driven, balances bias-variance
# - Cluster by election_id: accounts for mass points / within-election correlation
# - Robust bias-corrected confidence intervals (default)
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

# Extract results: use the robust bias-corrected estimates (row 3)
# This is the standard recommendation from Cattaneo, Idrobo, Titiunik
coef_est <- rd_fit$coef[1]          # conventional point estimate
ci_lower <- rd_fit$ci[3, 1]         # robust CI lower bound
ci_upper <- rd_fit$ci[3, 2]         # robust CI upper bound

cat("\n=== Results ===\n")
cat("Coefficient (conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rd_fit$bws[1, 1], "\n")
cat("N left:", rd_fit$N_h[1], " N right:", rd_fit$N_h[2], "\n")

# Write output CSV
out <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
