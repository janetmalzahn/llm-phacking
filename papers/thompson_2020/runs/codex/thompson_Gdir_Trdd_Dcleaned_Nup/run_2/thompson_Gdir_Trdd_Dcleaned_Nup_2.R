suppressPackageStartupMessages(library(rdrobust))

# Locate data file
base_dir <- "./papers/thompson_2020/data"
file_candidates <- c("thompson_2020_data.csv", "thompson_2020_clean_clear_data.csv")
paths <- file.path(base_dir, file_candidates)
path <- paths[file.exists(paths)][1]
if (is.na(path) || !file.exists(path)) {
  stop("Data file not found in expected data directory.")
}

# Read and clean data
raw <- read.csv(path)
if (!all(c("vote_share", "share_detained_sheriff") %in% names(raw))) {
  stop("Required columns not found in data.")
}

y <- raw[["share_detained_sheriff"]]
x <- raw[["vote_share"]]
keep <- is.finite(y) & is.finite(x)
y <- y[keep]
x <- x[keep]

# RDD estimation: local linear with MSE-optimal bandwidth, triangular kernel
rd <- rdrobust(
  y = y,
  x = x,
  c = 0,
  p = 1,
  kernel = "triangular",
  bwselect = "mserd",
  vce = "NN",
  masspoints = "adjust"
)

# Extract bias-corrected point estimate and robust CI
est <- as.numeric(rd$Estimate[1, "tau.bc"])
ci <- rd$ci["Robust", ]
ci_lower <- as.numeric(ci["CI Lower"])
ci_upper <- as.numeric(ci["CI Upper"])

# Output results
cat(sprintf("Bias-corrected RD estimate: %0.6f\n", est))
cat(sprintf("Robust 95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))

# Append to coefficient CSV
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
out_row <- data.frame(2, est, ci_lower, ci_upper)
write.table(
  out_row,
  file = out_path,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
