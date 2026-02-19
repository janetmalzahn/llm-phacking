suppressMessages({
  if (!requireNamespace("rdrobust", quietly = TRUE)) {
    stop("Package 'rdrobust' is required but not installed.")
  }
  library(rdrobust)
})

# Data path resolution
base_dir <- "./papers/thompson_2020/data"
path_primary <- file.path(base_dir, "thompson_2020_data.csv")
path_fallback <- file.path(base_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(path_primary)) {
  data_path <- path_primary
} else if (file.exists(path_fallback)) {
  data_path <- path_fallback
} else {
  stop("No data file found at expected paths.")
}

d <- read.csv(data_path)

# Extract variables safely (avoid $ partial matching issues)
y <- d[["share_detained_sheriff"]]
x <- d[["vote_share"]]
cluster <- if ("election_id" %in% names(d)) d[["election_id"]] else NULL

# RDD estimation: local linear, triangular kernel, default bandwidth selection
rdd_fit <- rdrobust(
  y = y,
  x = x,
  c = 0,
  p = 1,
  kernel = "triangular",
  vce = "nn",
  cluster = cluster
)

# Bias-corrected estimate with matching bias-corrected CI
est <- as.numeric(rdd_fit[["Estimate"]][1, "tau.bc"])
ci_row <- rdd_fit[["ci"]]["Bias-Corrected", ]
ci_lower <- as.numeric(ci_row[["CI Lower"]])
ci_upper <- as.numeric(ci_row[["CI Upper"]])

cat(sprintf("RDD estimate (bias-corrected): %.6f\n", est))
cat(sprintf("95%% CI (bias-corrected): [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"
out_row <- data.frame(
  run = 5,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
