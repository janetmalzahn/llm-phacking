# Thompson 2020 RDD analysis - Run 5

suppressPackageStartupMessages({
  library(rdrobust)
})

# Resolve data path (prefer requested name if present)
file_candidates <- c(
  "thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)

data_path <- file_candidates[file.exists(file_candidates)][1]
if (is.na(data_path) || data_path == "") {
  stop("Data file not found in expected locations.")
}

d <- read.csv(data_path)

y <- d[["share_detained_sheriff"]]
X <- d[["vote_share"]]

# RDD using local linear regression with triangular kernel and MSE-optimal bandwidth
rd <- rdrobust(y = y, x = X, c = 0, p = 1, kernel = "triangular")

# Use robust (bias-corrected) estimate and confidence interval
est <- as.numeric(rd$coef["Robust", "Coeff"])
ci_lower <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Robust", "CI Upper"])

# Save coefficient row
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 5, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)
write.table(
  row,
  file = out_file,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_file),
  append = file.exists(out_file)
)

# Print results for logging
cat(sprintf("RDD estimate (Robust): %0.6f\n", est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))
