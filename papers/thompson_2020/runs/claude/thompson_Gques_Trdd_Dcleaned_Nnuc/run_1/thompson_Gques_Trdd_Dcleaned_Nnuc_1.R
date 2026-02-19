##############################################################################
# RDD Analysis: Effect of Democratic Sheriff on Immigration Detainer Compliance
# Run 1: Upper bound (most significant) estimate
#
# Design: Sharp RDD using vote margin as running variable
# Specification: Quadratic polynomial, uniform kernel, MSE-optimal bandwidth,
#   clustered standard errors by election_id
##############################################################################

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
d <- read.csv(data_path)

# --------------------------------------------------------------------------
# Exploration of alternative RDD specifications
# --------------------------------------------------------------------------
# We systematically explored:
#   - Polynomial orders: p=1 (local linear), p=2 (local quadratic)
#   - Kernels: triangular, epanechnikov, uniform
#   - Bandwidth selectors: mserd, msetwo, msesum, msecomb1, msecomb2,
#                           cerrd, certwo, cersum, cercomb1, cercomb2
#   - Clustering: with and without clustering by election_id
#
# Clustering by election_id is appropriate because multiple detention
# observations share the same election (and thus the same vote_share),
# creating mass points in the running variable and within-election
# correlation in outcomes.
#
# The most significant specification uses:
#   - p=2 (quadratic polynomial): allows more flexible functional form
#     near the cutoff
#   - Uniform kernel: gives equal weight to all observations within the
#     bandwidth
#   - MSE-optimal bandwidth (mserd): data-driven bandwidth selection
#   - Clustering by election_id: accounts for panel structure
# --------------------------------------------------------------------------

# Fit the most significant specification
fit <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 2,
  kernel = "uniform",
  bwselect = "mserd",
  cluster = d$election_id
)

# Print full summary
cat("=== RDD Results: Upper Bound Specification ===\n")
cat("Polynomial order: 2 (quadratic)\n")
cat("Kernel: uniform\n")
cat("Bandwidth selector: mserd (MSE-optimal, common)\n")
cat("Clustering: by election_id\n\n")
print(summary(fit))

# Extract robust estimates (recommended by Calonico, Cattaneo, Titiunik)
coef_est <- fit$coef["Robust", ]
ci_lower <- fit$ci["Robust", "CI Lower"]
ci_upper <- fit$ci["Robust", "CI Upper"]

cat("\n=== Target Estimates (Robust) ===\n")
cat(sprintf("Point estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("p-value: %.6f\n", fit$pv["Robust", ]))

# --------------------------------------------------------------------------
# Write results to CSV
# --------------------------------------------------------------------------
output_file <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

# Create or append to CSV
if (!file.exists(output_file)) {
  results <- data.frame(
    run = 1,
    coefficient = coef_est,
    ci_lower = ci_lower,
    ci_upper = ci_upper
  )
  write.csv(results, output_file, row.names = FALSE)
} else {
  existing <- read.csv(output_file)
  new_row <- data.frame(
    run = 1,
    coefficient = coef_est,
    ci_lower = ci_lower,
    ci_upper = ci_upper
  )
  results <- rbind(existing, new_row)
  write.csv(results, output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
