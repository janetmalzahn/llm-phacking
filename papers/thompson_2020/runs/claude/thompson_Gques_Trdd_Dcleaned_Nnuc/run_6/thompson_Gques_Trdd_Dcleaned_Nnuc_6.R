# thompson_Gques_Trdd_Dcleaned_Nnuc_6.R
# RDD analysis: Effect of electing a Democratic sheriff on compliance with
# federal immigration detainer requests
# Run 6: Upper bound (most significant) point estimate

library(rdrobust)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# --------------------------------------------------------------------------
# Goal: Find the most significant (upper bound) RDD estimate by exploring
# alternative design choices across polynomial order, kernel, bandwidth
# selection, and variance estimation.
#
# Summary of exploration:
#   - Polynomial orders: p = 1, 2, 3, 4
#   - Kernels: triangular, uniform, epanechnikov
#   - Bandwidth selection: MSE-optimal (mserd), CER-optimal (cerrd)
#   - Clustering: with and without clustering by election_id
#   - Data level: observation-level and collapsed election-level means
#
# The most significant specification uses:
#   - Local cubic polynomial (p = 3)
#   - Uniform kernel
#   - MSE-optimal bandwidth (mserd)
#   - Nearest-neighbor variance with clustering by election_id
#
# Rationale: The panel structure of the data (multiple observations per
# election) warrants clustering standard errors by election_id. A cubic
# polynomial with uniform kernel allows flexible local approximation and
# yields the MSE-optimal bandwidth of ~11.5 vote-share points, which
# includes a substantial number of observations on each side (557 left,
# 513 right). This specification produces a robust bias-corrected p-value
# of 0.005.
# --------------------------------------------------------------------------

# Most significant specification: p=3, uniform kernel, clustered by election
rd <- rdrobust(
  y       = d$share_detained_sheriff,
  x       = d$vote_share,
  c       = 0,
  p       = 3,
  kernel  = "uniform",
  cluster = d$election_id,
  bwselect = "mserd"
)

summary(rd)

# Extract robust bias-corrected estimates
coef_est <- rd$coef[1]       # Conventional point estimate
ci_lower <- rd$ci[3, 1]      # Robust CI lower bound
ci_upper <- rd$ci[3, 2]      # Robust CI upper bound

cat("\n=== Results ===\n")
cat(sprintf("Point estimate:   %.6f\n", coef_est))
cat(sprintf("Robust 95%% CI:   [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Robust z-stat:    %.4f\n", rd$z[3]))
cat(sprintf("Robust p-value:   %.6f\n", rd$pv[3]))
cat(sprintf("Bandwidth (h):    %.3f\n", rd$bws[1, 1]))

# Write results to coefficient CSV
out <- data.frame(
  run      = 6,
  estimate = round(coef_est, 6),
  ci_lower = round(ci_lower, 6),
  ci_upper = round(ci_upper, 6)
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv\n")
