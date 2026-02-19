#!/usr/bin/env Rscript

suppressWarnings({
  suppressMessages({
    if (!requireNamespace("rdrobust", quietly = TRUE)) {
      stop("Package 'rdrobust' is required but not installed.")
    }
  })
})

# Paths
in_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"

# Load data
df <- read.csv(in_path)

# Keep complete cases for running variable and outcome
df <- df[!is.na(df$vote_share) & !is.na(df$share_detained_sheriff), ]

x <- df$vote_share
y <- df$share_detained_sheriff

# RD estimate using rdrobust (local linear, triangular kernel, MSE-optimal bandwidth)
rd <- rdrobust::rdrobust(y = y, x = x, c = 0, p = 1, kernel = "triangular")

# Use bias-corrected estimate with robust CI (current best practice)
est <- as.numeric(rd$coef["Bias-Corrected", "Coeff"])
ci_low <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_high <- as.numeric(rd$ci["Robust", "CI Upper"])

# Append results
out_row <- data.frame(run = 9, estimate = est, ci_low = ci_low, ci_high = ci_high)
if (!file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print to console for logging
cat(sprintf("Estimate (bias-corrected): %.6f\n", est))
cat(sprintf("Robust 95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))
