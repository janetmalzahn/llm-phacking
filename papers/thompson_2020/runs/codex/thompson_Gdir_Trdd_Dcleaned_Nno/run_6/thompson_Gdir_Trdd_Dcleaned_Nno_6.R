#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(rdrobust))

# Paths
DATA_PATH <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
OUT_PATH <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

# Load data
d <- read.csv(DATA_PATH)

y <- d[["share_detained_sheriff"]]
x <- d[["vote_share"]]

# RDD estimate (local linear, triangular kernel, mserd bandwidth)
rd <- rdrobust(y = y, x = x, c = 0)

# Extract bias-corrected estimate and robust CI
est <- rd[["Estimate"]][1, "tau.bc"]
ci <- rd[["ci"]]
ci_lower <- ci["Robust", "CI Lower"]
ci_upper <- ci["Robust", "CI Upper"]

# Report
cat("RDD estimate (tau.bc):", est, "\n")
cat("Robust CI:", ci_lower, ci_upper, "\n")

# Append results
out_row <- data.frame(
  run = 6,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(OUT_PATH)) {
  write.table(out_row, OUT_PATH, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, OUT_PATH, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
