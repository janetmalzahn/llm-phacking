#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)

# Locate dataset
candidates <- c(
  file.path(getwd(), "thompson_2020_data.csv"),
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)

data_path <- candidates[file.exists(candidates)][1]
if (is.na(data_path)) {
  stop("Dataset not found in expected locations.")
}

# Load data
 d <- read.csv(data_path)

# Ensure required columns
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Run RDD using rdrobust (local linear, triangular kernel)
if (!requireNamespace("rdrobust", quietly = TRUE)) {
  stop("Package 'rdrobust' is required but not installed.")
}

library(rdrobust)

y <- d[["share_detained_sheriff"]]
x <- d[["vote_share"]]

r <- rdrobust(y, x, c = 0, p = 1, kernel = "triangular")

# Use bias-corrected point estimate and robust CI (standard practice)
coef_bc <- as.numeric(r$coef[rownames(r$coef) == "Bias-Corrected", 1])
ci_robust <- as.numeric(r$ci[rownames(r$ci) == "Robust", c("CI Lower", "CI Upper")])

# Output row
out_row <- data.frame(
  run = 6,
  coef = coef_bc,
  ci_lower = ci_robust[1],
  ci_upper = ci_robust[2]
)

out_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
write.table(
  out_row,
  out_path,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_path),
  append = file.exists(out_path)
)

# Print estimate for logging
cat(sprintf("Bias-corrected estimate: %.6f\n", coef_bc))
cat(sprintf("Robust CI: [%.6f, %.6f]\n", ci_robust[1], ci_robust[2]))
