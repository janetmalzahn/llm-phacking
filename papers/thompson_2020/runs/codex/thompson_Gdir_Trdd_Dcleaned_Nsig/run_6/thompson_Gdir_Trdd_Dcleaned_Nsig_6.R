# RDD analysis for Democratic sheriff election threshold

suppressWarnings({
  suppressPackageStartupMessages({
    library(rdrobust)
  })
})

# Data path selection
base_dir <- "./papers/thompson_2020/data"
path_primary <- file.path(base_dir, "thompson_2020_data.csv")
path_fallback <- file.path(base_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(path_primary)) {
  data_path <- path_primary
} else if (file.exists(path_fallback)) {
  data_path <- path_fallback
} else {
  stop("Data file not found in allowed data directory.")
}

# Load data
Dat <- read.csv(data_path)

# Ensure required columns exist
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(Dat))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop missing values for running/outcome variables
Dat_use <- Dat[!is.na(Dat$vote_share) & !is.na(Dat$share_detained_sheriff), ]

# RDD using local linear regression with triangular kernel
rdr <- rdrobust(y = Dat_use$share_detained_sheriff,
               x = Dat_use$vote_share,
               c = 0,
               p = 1,
               kernel = "triangular")

# Extract conventional estimate and CI
# rdrobust returns rows: Conventional, Bias-corrected, Robust
est <- as.numeric(rdr$coef[1])
ci_low <- as.numeric(rdr$ci[1, 1])
ci_high <- as.numeric(rdr$ci[1, 2])

# Report to console
cat("RDD estimate (Conventional):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 6, coef = est, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
