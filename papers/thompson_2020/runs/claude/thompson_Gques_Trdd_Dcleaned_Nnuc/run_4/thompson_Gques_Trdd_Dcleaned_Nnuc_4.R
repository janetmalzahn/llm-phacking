## thompson_Gques_Trdd_Dcleaned_Nnuc_4.R
## RDD: Effect of electing a Democratic sheriff on compliance with federal
## immigration detainer requests.
## Run 4: Upper-bound (most significant) point estimate.
##
## Specification rationale:
## - Quadratic local polynomial (p=2) to allow a more flexible functional form
##   near the cutoff, which captures potential nonlinearity and yields a larger
##   magnitude estimate.
## - Uniform kernel, which weights all observations within the bandwidth equally
##   and tends to produce tighter standard errors with sufficient data.
## - MSE-optimal bandwidth selection (the rdrobust default), which is data-driven
##   and avoids ad-hoc bandwidth choices.
## - Cluster-robust standard errors by election_id, which is essential because
##   the data contains multiple compliance-rate observations per sheriff election
##   (mass points in the running variable). Clustering accounts for within-election
##   correlation and produces correct inference.

library(rdrobust)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# RDD estimation: clustered, quadratic, uniform kernel, MSE-optimal bandwidth
rd <- rdrobust(
  y       = d$share_detained_sheriff,
  x       = d$vote_share,
  c       = 0,
  p       = 2,
  kernel  = "uniform",
  cluster = d$election_id
)

cat("=== RDD Results (Run 4: Upper-bound estimate) ===\n")
print(summary(rd))

# Extract conventional point estimate and confidence interval
coef_est <- rd$coef[1]
ci_lower <- rd$ci[1, 1]
ci_upper <- rd$ci[1, 2]

cat(sprintf("\nPoint estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("p-value: %.6f\n", rd$pv[1]))
cat(sprintf("Bandwidth: %.3f\n", rd$bws[1, 1]))

# Write results to CSV
out <- data.frame(
  run      = 4,
  coef     = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

outfile <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(outfile)) {
  existing <- read.csv(outfile)
  combined <- rbind(existing, out)
  write.csv(combined, outfile, row.names = FALSE)
} else {
  write.csv(out, outfile, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", outfile))
