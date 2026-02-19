## thompson_Gdir_Trdd_Dcleaned_Nup_3.R
## RDD: Effect of electing a Democratic sheriff on detention compliance
## Uses rdrobust with MSE-optimal bandwidth and robust bias-corrected inference

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff wins when vote_share > 0

# Estimate RDD using rdrobust
# - Local linear regression (p = 1)
# - MSE-optimal bandwidth selection
# - Triangular kernel (default, gives most weight to obs near cutoff)
# - Robust bias-corrected confidence intervals (Calonico, Cattaneo, Titiunik 2014)
# - Cluster standard errors by election_id (multiple obs per election)
rdd_fit <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  bwselect = "mserd",
  cluster = d$election_id
)

# Print summary
summary(rdd_fit)

# Extract estimate and robust bias-corrected CI
# coef[1] = conventional, coef[2] = bias-corrected, coef[3] = robust
# Report conventional point estimate with robust CI (best practice per CCT 2014)
coef_est <- rdd_fit$coef[1]
ci_lower <- rdd_fit$ci["Robust", "CI Lower"]
ci_upper <- rdd_fit$ci["Robust", "CI Upper"]

cat("\n=== RDD Results ===\n")
cat("Coefficient (conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rdd_fit$bws["h", "left"], "(left),", rdd_fit$bws["h", "right"], "(right)\n")
cat("N effective (left):", rdd_fit$N_h[1], "  N effective (right):", rdd_fit$N_h[2], "\n")

# Write results to CSV
out_row <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
