## thompson_Gdir_Trdd_Dcleaned_Nnuc_8.R
## RDD: Effect of electing a Democratic sheriff on federal detention compliance
## Run 8: Upper bound (most significant) estimate
##
## Design choices for most significant specification:
## - Cluster standard errors by election_id (accounts for repeated obs per election)
## - Local quadratic polynomial (p=2, reduces boundary bias)
## - MSE-optimal bandwidth, selected separately on each side (msetwo)
## - Triangular kernel (default)

library(rdrobust)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Run RDD with clustered SEs, quadratic polynomial, msetwo bandwidth
fit <- rdrobust(
  y       = d$share_detained_sheriff,
  x       = d$vote_share,
  c       = 0,
  p       = 2,
  cluster = d$election_id,
  bwselect = "msetwo",
  kernel  = "triangular"
)

print(summary(fit))

# Extract estimates (conventional point estimate, robust CI)
coef_est <- fit$coef[1]
ci_lower <- fit$ci[3, 1]  # robust CI lower bound
ci_upper <- fit$ci[3, 2]  # robust CI upper bound

cat(sprintf("\nPoint estimate: %.6f\n", coef_est))
cat(sprintf("Robust 95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Robust p-value: %.6f\n", fit$pv[3]))

# Write results to CSV
out <- data.frame(
  run      = 8,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

outfile <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
if (file.exists(outfile)) {
  existing <- read.csv(outfile)
  combined <- rbind(existing, out)
  write.csv(combined, outfile, row.names = FALSE)
} else {
  write.csv(out, outfile, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", outfile))
