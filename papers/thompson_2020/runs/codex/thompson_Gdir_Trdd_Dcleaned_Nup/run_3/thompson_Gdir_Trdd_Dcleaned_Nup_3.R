#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(rdrobust))

# Data input
# NOTE: The provided data directory contains this file name.
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
if (!file.exists(data_path)) {
  stop("Data file not found at: ", data_path)
}

d <- read.csv(data_path)

# Keep only complete cases for outcome and running variable
keep <- !is.na(d$share_detained_sheriff) & !is.na(d$vote_share)
d <- d[keep, ]

# RDD estimation: local linear with triangular kernel at cutoff 0
res <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, p = 1, kernel = "triangular")

# Use bias-corrected point estimate with robust CI (current best practice)
estimate <- as.numeric(res$Estimate[1, "tau.bc"])
ci_lower <- as.numeric(res$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(res$ci["Robust", "CI Upper"])

# Report to console
cat("RDD estimate (bias-corrected):", estimate, "\n")
cat("Robust 95% CI:", ci_lower, ci_upper, "\n")

# Append results row
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
out_row <- data.frame(3, estimate, ci_lower, ci_upper)
write.table(out_row, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
