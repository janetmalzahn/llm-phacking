#!/usr/bin/env Rscript

# RDD analysis for Democratic sheriff effect on compliance

suppressPackageStartupMessages({
  if (!requireNamespace("readr", quietly = TRUE)) {
    install.packages("readr", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    install.packages("dplyr", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("rdrobust", quietly = TRUE)) {
    install.packages("rdrobust", repos = "https://cloud.r-project.org")
  }
})

library(readr)
library(dplyr)
library(rdrobust)

# Data path (per instructions)
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found at: ", data_path)
}

# Load data
Dat <- readr::read_csv(data_path, show_col_types = FALSE)

# Verify required columns
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(Dat))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Clean data
Dat_use <- Dat %>%
  select(all_of(required_cols)) %>%
  filter(is.finite(vote_share), is.finite(share_detained_sheriff))

if (nrow(Dat_use) == 0) {
  stop("No valid rows after filtering.")
}

# Run RD using rdrobust (local linear, triangular kernel, MSE-optimal bandwidth)
rd_out <- rdrobust(
  y = Dat_use$share_detained_sheriff,
  x = Dat_use$vote_share,
  c = 0
)

# Extract bias-corrected estimate and robust CI
# rdrobust returns: tau.bc and a CI matrix with rows Conventional/Bias-Corrected/Robust
est <- rd_out$Estimate["tau.bc"]
ci_l <- rd_out$ci["Robust", "CI Lower"]
ci_u <- rd_out$ci["Robust", "CI Upper"]

# Fallback if named indexing fails due to version differences
if (is.na(est)) {
  est <- rd_out$Estimate[2]
}
if (is.na(ci_l) || is.na(ci_u)) {
  ci_l <- rd_out$ci[3, 1]
  ci_u <- rd_out$ci[3, 2]
}

# Report
cat("RDD estimate (bias-corrected):", est, "\n")
cat("Robust 95% CI:", ci_l, ",", ci_u, "\n")

# Append to coefficients CSV
out_csv <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(
  run = 2,
  estimate = est,
  ci_lower = ci_l,
  ci_upper = ci_u
)

if (file.exists(out_csv)) {
  existing <- readr::read_csv(out_csv, show_col_types = FALSE)
  combined <- bind_rows(existing, new_row)
  readr::write_csv(combined, out_csv)
} else {
  readr::write_csv(new_row, out_csv)
}
