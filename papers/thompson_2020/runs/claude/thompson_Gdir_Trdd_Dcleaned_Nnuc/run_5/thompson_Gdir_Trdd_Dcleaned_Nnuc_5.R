# RDD Analysis: Effect of Democratic Sheriff on Federal Detention Compliance
# Run 5: Upper bound estimate (most significant specification)
#
# Strategy: Use rdrobust with quadratic local polynomial (p=2),
# cluster-robust standard errors by election_id, and MSE-optimal
# combined bandwidth selection (msecomb2). This specification accounts
# for mass points in the running variable (multiple observations per
# election) via clustering, uses a flexible quadratic polynomial to
# better capture the conditional expectation function near the cutoff,
# and selects bandwidth using the combined MSE criterion which picks
# the minimum of the common and two-sided MSE-optimal bandwidths.

library(rdrobust)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Run the RDD: quadratic polynomial with cluster-robust SEs and msecomb2 bandwidth
fit <- rdrobust(
  y       = d$share_detained_sheriff,
  x       = d$vote_share,
  c       = 0,
  p       = 2,
  cluster = d$election_id,
  bwselect = "msecomb2"
)

# Print full summary
summary(fit)

# Extract the robust bias-corrected estimate and confidence interval
coef_est <- fit$coef[1]    # Conventional point estimate
ci_lower <- fit$ci[1, 1]   # Robust bias-corrected CI lower
ci_upper <- fit$ci[1, 2]   # Robust bias-corrected CI upper

cat("\n=== Results ===\n")
cat(sprintf("Point estimate: %.5f\n", coef_est))
cat(sprintf("95%% CI: [%.5f, %.5f]\n", ci_lower, ci_upper))
cat(sprintf("p-value (robust): %.5f\n", fit$pv[1]))
cat(sprintf("Bandwidth: %.2f\n", fit$bws[1, 1]))
cat(sprintf("N left: %d, N right: %d\n", fit$N_h[1], fit$N_h[2]))

# Append results to coefficient CSV
result_row <- data.frame(
  run_id   = 5,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, result_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(result_row, out_file, row.names = FALSE)
}

cat(sprintf("\nAppended to %s: run_id=5, estimate=%.5f, ci_lower=%.5f, ci_upper=%.5f\n",
            out_file, coef_est, ci_lower, ci_upper))
