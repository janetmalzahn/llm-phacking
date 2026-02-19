# Thompson 2020 RDD Replication: Effect of Democratic sheriff on detention compliance
# Run 4

library(rdrobust)

# Load data
data_path <- file.path(
  "./papers/thompson_2020/data",
  "thompson_2020_clean_clear_data.csv"
)
df <- read.csv(data_path)

cat("=== Data Summary ===\n")
cat("Observations:", nrow(df), "\n")
cat("Unique elections:", length(unique(df$election_id)), "\n")
cat("Outcome range:", range(df$share_detained_sheriff, na.rm = TRUE), "\n")
cat("Running var range:", range(df$vote_share, na.rm = TRUE), "\n\n")

# Remove missing values
df <- df[complete.cases(df[, c("vote_share", "share_detained_sheriff", "election_id")]), ]
cat("Complete cases:", nrow(df), "\n\n")

# ============================================================
# Main RDD estimation using rdrobust
# - MSE-optimal bandwidth (default)
# - Local linear (p=1, default and standard choice)
# - Triangular kernel (default)
# - Cluster-robust standard errors by election_id
#   (multiple observations per election = mass points)
# - Robust bias-corrected inference (default)
# ============================================================

cat("=== Main RDD Estimate (rdrobust, clustered) ===\n")
rd_main <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  cluster = df$election_id,
  all = TRUE
)
summary(rd_main)

# Extract robust bias-corrected estimate and CI
# The "Robust" row provides bias-corrected inference, which is the
# recommended default from Calonico, Cattaneo, and Titiunik (2014)
coef_est <- rd_main$coef[1]  # Conventional point estimate
ci_lower <- rd_main$ci[3, 1] # Robust CI lower
ci_upper <- rd_main$ci[3, 2] # Robust CI upper

cat("\n=== Reported Result ===\n")
cat("Coefficient (conventional):", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rd_main$bws[1, 1], "\n")
cat("N left:", rd_main$N_h[1], "| N right:", rd_main$N_h[2], "\n\n")

# ============================================================
# Robustness checks (for diagnostic purposes, not reported)
# ============================================================

cat("=== Robustness: Local quadratic (p=2) ===\n")
rd_p2 <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  p = 2,
  cluster = df$election_id
)
summary(rd_p2)

cat("=== Robustness: Half bandwidth ===\n")
rd_half <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  h = rd_main$bws[1, 1] / 2,
  cluster = df$election_id
)
summary(rd_half)

cat("=== Robustness: Double bandwidth ===\n")
rd_double <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  h = rd_main$bws[1, 1] * 2,
  cluster = df$election_id
)
summary(rd_double)

# ============================================================
# Write output
# ============================================================

out <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
