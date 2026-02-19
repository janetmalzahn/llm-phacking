#!/usr/bin/env Rscript

suppressWarnings(suppressMessages({
  if (!requireNamespace('rdrobust', quietly = TRUE)) {
    stop('Package rdrobust is required but not installed.')
  }
  library(rdrobust)
}))

# Resolve data path
base_data_dir <- './papers/thompson_2020/data'
path_primary <- file.path(base_data_dir, 'thompson_2020_data.csv')
path_fallback <- file.path(base_data_dir, 'thompson_2020_clean_clear_data.csv')

if (file.exists(path_primary)) {
  data_path <- path_primary
} else if (file.exists(path_fallback)) {
  data_path <- path_fallback
} else {
  stop('No data file found in data directory.')
}

d <- read.csv(data_path)

# Validate required columns
required_cols <- c('vote_share', 'share_detained_sheriff')
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste('Missing required columns:', paste(missing_cols, collapse = ', ')))
}

# Drop missing values in running variable or outcome
analysis <- d[!is.na(d$vote_share) & !is.na(d$share_detained_sheriff), ]

# Run RDD with local linear regression and robust bias-corrected inference
rdd_out <- rdrobust(
  y = analysis$share_detained_sheriff,
  x = analysis$vote_share,
  c = 0,
  p = 1,
  kernel = 'triangular'
)

# Extract bias-corrected estimate and robust CI
# rdrobust stores estimates in a 1x4 matrix with named columns
# CI matrix rows: Conventional, Bias-Corrected, Robust
est_bc <- as.numeric(rdd_out$Estimate[1, 'tau.bc'])
ci_rb <- rdd_out$ci['Robust', ]
ci_lower <- as.numeric(ci_rb[1])
ci_upper <- as.numeric(ci_rb[2])

# Write coefficient row
out_path <- 'thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv'
out_row <- data.frame(run = 7, coef = est_bc, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  write.table(out_row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_path, sep = ',', row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print result for logging
cat('RDD estimate (bias-corrected):', est_bc, '\n')
cat('Robust 95% CI:', ci_lower, ci_upper, '\n')
