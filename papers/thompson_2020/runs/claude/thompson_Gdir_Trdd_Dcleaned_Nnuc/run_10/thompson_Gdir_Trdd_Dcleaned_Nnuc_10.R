# thompson_Gdir_Trdd_Dcleaned_Nnuc_10.R
# RDD analysis: Effect of electing a Democratic sheriff on federal detention compliance
# Run 10: Upper bound estimate (most significant specification)
#
# Specification rationale:
#   - Local quadratic polynomial (p=2) to allow more flexible functional form near cutoff
#   - Uniform kernel to weight all observations within bandwidth equally
#   - Cluster-robust standard errors on election_id (multiple observations per election)
#   - MSE-optimal bandwidth selection (rdrobust default)
#   - Robust bias-corrected inference (rdrobust default)

library(rdrobust)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Run RDD with local quadratic, uniform kernel, clustered SEs
rd <- rdrobust(
  y       = d$share_detained_sheriff,
  x       = d$vote_share,
  c       = 0,
  p       = 2,
  kernel  = "uniform",
  cluster = d$election_id
)

# Extract robust bias-corrected estimate and CI
coef_est <- rd$coef["Robust", ]
ci_lower <- rd$ci["Robust", 1]
ci_upper <- rd$ci["Robust", 2]

cat("=== RDD Results (Run 10: Upper Bound) ===\n")
cat("Specification: local quadratic, uniform kernel, clustered SEs, MSE-optimal BW\n")
cat("Bandwidth (h):", rd$bws[1, 1], "\n")
cat("N left:", rd$N_h[1], "  N right:", rd$N_h[2], "\n")
cat("Point estimate (robust):", coef_est, "\n")
cat("95% CI (robust):", ci_lower, ",", ci_upper, "\n")
cat("p-value (robust):", rd$pv["Robust", ], "\n")

# Write results to CSV
out <- data.frame(
  run_id   = 10,
  coeff    = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

outfile <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(outfile)) {
  write.table(out, file = outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = outfile, row.names = FALSE)
}

cat("\nResults appended to", outfile, "\n")
