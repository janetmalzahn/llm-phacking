# thompson_Gdir_Trdd_Dcleaned_Nsig_2.R
# Regression Discontinuity Design: Effect of electing a Democratic sheriff
# on compliance with federal detention requests.

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
df <- read.csv(data_path)

# Running variable: vote_share (Democratic vote margin, 0 = threshold)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)

# Standard RDD using rdrobust with MSE-optimal bandwidth (default)
rdd_fit <- rdrobust(y = df$share_detained_sheriff,
                    x = df$vote_share,
                    c = 0,
                    kernel = "triangular",
                    bwselect = "mserd",
                    cluster = df$election_id)

# Print summary
summary(rdd_fit)

# Extract coefficient and 95% confidence interval (robust)
coef_est <- rdd_fit$coef["Robust", "Coeff"]
ci_lower <- rdd_fit$ci["Robust", "CI Lower"]
ci_upper <- rdd_fit$ci["Robust", "CI Upper"]

cat("\n=== RDD Results ===\n")
cat("Coefficient (Robust):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rdd_fit$bws[1, 1], "\n")
cat("N left:", rdd_fit$N_h[1], "  N right:", rdd_fit$N_h[2], "\n")

# Write results to coefficient CSV
out_row <- data.frame(run = 2,
                      coefficient = coef_est,
                      ci_lower = ci_lower,
                      ci_upper = ci_upper)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"

if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, append = TRUE,
              sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to", coeff_file, "\n")
