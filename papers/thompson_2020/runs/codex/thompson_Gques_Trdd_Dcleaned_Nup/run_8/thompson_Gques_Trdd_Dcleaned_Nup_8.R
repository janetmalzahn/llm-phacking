#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rdrobust)
})

# Data path (use expected filename if present; otherwise fall back to available file)
expected_path <- "./papers/thompson_2020/data/thompson_2020_data.csv"
fallback_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

data_path <- if (file.exists(expected_path)) expected_path else fallback_path
if (!file.exists(data_path)) {
  stop("Data file not found in allowed data directory.")
}

# Load data
raw <- read.csv(data_path)

# Keep needed columns and drop missing values
if (!all(c("vote_share", "share_detained_sheriff", "election_id") %in% names(raw))) {
  stop("Required columns not found in data.")
}

d <- raw[!is.na(raw$vote_share) & !is.na(raw$share_detained_sheriff), ]

# Running variable and outcome
x <- d$vote_share
y <- d$share_detained_sheriff
cl <- d$election_id

# RDD estimation (local linear, triangular kernel) with cluster-robust SEs
res <- rdrobust(y, x, c = 0, p = 1, kernel = "triangular", cluster = cl)

# Use bias-corrected point estimate with robust confidence interval
coef <- as.numeric(res$Estimate[1, "tau.bc"])
ci_lower <- as.numeric(res$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(res$ci["Robust", "CI Upper"])

# Print results to console
cat(sprintf("RDD estimate (bias-corrected): %0.6f\n", coef))
cat(sprintf("Robust 95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_file <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(run = 8, coef = coef, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
