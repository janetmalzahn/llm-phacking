#!/usr/bin/env Rscript

# RDD analysis for Thompson 2020 sheriff elections

suppressMessages({
  if (!requireNamespace('rdrobust', quietly = TRUE)) {
    stop('Package rdrobust is required but not installed.')
  }
})

primary_path <- './papers/thompson_2020/data/thompson_2020_data.csv'
fallback_path <- './papers/thompson_2020/data/thompson_2020_clean_clear_data.csv'
input_path <- if (file.exists(primary_path)) primary_path else fallback_path

# Load data
if (!file.exists(input_path)) {
  stop('Input data not found at expected paths: ', primary_path, ' or ', fallback_path)
}

df <- read.csv(input_path, check.names = FALSE)
# Drop any columns with NA names (can occur with empty header columns)
df <- df[, !is.na(names(df))]

# Basic checks
required_cols <- c('vote_share', 'share_detained_sheriff')
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop('Missing required columns: ', paste(missing_cols, collapse = ', '))
}

# Drop rows with missing key variables
analysis_df <- df[!is.na(df$vote_share) & !is.na(df$share_detained_sheriff), ]

# Run RDD (local linear, triangular kernel; rdrobust default)
rd <- rdrobust::rdrobust(
  y = analysis_df$share_detained_sheriff,
  x = analysis_df$vote_share,
  c = 0
)

# Extract conventional estimate and 95% CI
# rdrobust returns vectors: Estimate[1]=conventional, [2]=bias-corrected, [3]=robust
est <- as.numeric(rd$Estimate[1])
ci_lower <- as.numeric(rd$ci[1, 1])
ci_upper <- as.numeric(rd$ci[1, 2])

# Report to console
cat('RDD estimate (conventional):', est, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results to CSV
out_path <- 'thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv'
row <- data.frame(run = 5, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  existing <- tryCatch(read.csv(out_path), error = function(e) NULL)
  if (is.null(existing)) {
    write.csv(row, out_path, row.names = FALSE)
  } else {
    write.table(row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
  }
} else {
  write.csv(row, out_path, row.names = FALSE)
}
