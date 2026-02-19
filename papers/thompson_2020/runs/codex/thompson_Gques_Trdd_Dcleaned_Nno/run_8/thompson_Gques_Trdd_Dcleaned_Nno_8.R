#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rdrobust)
})

run_id <- 8

# Locate data file
base_data_dir <- "./papers/thompson_2020/data"
primary_file <- file.path(base_data_dir, "thompson_2020_data.csv")
fallback_file <- file.path(base_data_dir, "thompson_2020_clean_clear_data.csv")

data_file <- if (file.exists(primary_file)) primary_file else fallback_file
if (!file.exists(data_file)) {
  stop("Data file not found: ", primary_file, " or ", fallback_file)
}

# Read data
# Use [[ ]] to avoid partial matching issues with $ in some environments
raw <- read.csv(data_file)

required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

y <- raw[["share_detained_sheriff"]]
x <- raw[["vote_share"]]

# RDD estimation (sharp RD) at cutoff 0
rd <- rdrobust(y = y, x = x, c = 0)

coef_robust <- rd[["coef"]]["Robust", "Coeff"]
ci_robust <- rd[["ci"]]["Robust", ]
ci_lower <- ci_robust["CI Lower"]
ci_upper <- ci_robust["CI Upper"]

# Report
cat("RDD estimate (robust):", coef_robust, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to coefficient file
out_file <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
row <- data.frame(
  run = run_id,
  estimate = coef_robust,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
