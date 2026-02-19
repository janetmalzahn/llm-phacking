# RDD Analysis: Effect of electing a Democratic sheriff on detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nup | Run: 6

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Cutoff: 0

# Use rdrobust with MSE-optimal bandwidth and triangular kernel (default)
# This is the standard, credible approach for sharp RDD estimation
rdd_fit <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  kernel = "triangular",
  bwselect = "mserd"
)

# Print full summary
summary(rdd_fit)

# Extract the conventional estimate and robust confidence interval
# Following best practices (Cattaneo, Idrobo, Titiunik 2019), report the
# conventional point estimate with the robust bias-corrected confidence interval
coef_est <- rdd_fit$coef["Conventional", ]
ci_lower <- rdd_fit$ci["Robust", "CI Lower"]
ci_upper <- rdd_fit$ci["Robust", "CI Upper"]

cat("\n--- Results ---\n")
cat("RDD Estimate (Conventional):", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rdd_fit$bws["h", "left"], "(left),", rdd_fit$bws["h", "right"], "(right)\n")
cat("N (left):", rdd_fit$N_h[1], " N (right):", rdd_fit$N_h[2], "\n")

# Append result to coefficient CSV
out_row <- data.frame(
  run = 6,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("\nResults appended to:", csv_path, "\n")
