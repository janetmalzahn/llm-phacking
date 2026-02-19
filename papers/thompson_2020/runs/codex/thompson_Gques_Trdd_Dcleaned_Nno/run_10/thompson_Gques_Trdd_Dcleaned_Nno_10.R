# RDD analysis for Democratic sheriff election effect on detainer compliance

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
output_csv <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"

# Load data
df <- read.csv(input_path)

# Ensure expected columns exist
required_cols <- c("share_detained_sheriff", "vote_share")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Run RDD using rdrobust (local linear, triangular kernel, MSE-optimal bandwidth)
if (!requireNamespace("rdrobust", quietly = TRUE)) {
  stop("Package 'rdrobust' is required but not installed.")
}

library(rdrobust)
rd <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0)

# Extract bias-corrected estimate with robust CI
est <- as.numeric(rd$Estimate[1, "tau.bc"])
ci_lower <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Robust", "CI Upper"])

# Write/append results
if (!file.exists(output_csv)) {
  write.table(
    data.frame(run_id = integer(), estimate = numeric(), ci_lower = numeric(), ci_upper = numeric()),
    file = output_csv,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

write.table(
  data.frame(run_id = 10, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper),
  file = output_csv,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)

# Print results to console
cat(sprintf("Estimated effect (tau.bc): %0.6f\n", est))
cat(sprintf("Robust 95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))
