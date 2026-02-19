#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rdrobust)
})

# Resolve data path
cwd <- getwd()

data_candidates <- c(
  file.path(cwd, "thompson_2020_data.csv"),
  file.path(cwd, "..", "..", "..", "..", "data", "thompson_2020_data.csv"),
  file.path(cwd, "..", "..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
)

data_path <- data_candidates[file.exists(data_candidates)][1]
if (is.na(data_path)) {
  stop("No data file found. Looked for thompson_2020_data.csv and thompson_2020_clean_clear_data.csv.")
}

# Load data
# Use check.names = TRUE for stable column access
 d <- read.csv(data_path, check.names = TRUE)

required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Run RDD with local linear regression and triangular kernel
rdd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular"
)

# Extract robust estimate and confidence interval
est <- as.numeric(rdd$coef["Robust", "Coeff"])
ci_low <- as.numeric(rdd$ci["Robust", "CI Lower"])
ci_high <- as.numeric(rdd$ci["Robust", "CI Upper"])

# Report
cat("Data file:", data_path, "\n")
cat("RDD estimate (robust):", est, "\n")
cat("95% CI (robust): [", ci_low, ", ", ci_high, "]\n", sep = "")

# Append results
out_file <- file.path(cwd, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv")

row <- data.frame(
  run = 3,
  estimate = est,
  ci_lower = ci_low,
  ci_upper = ci_high
)

if (!file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
