# RDD analysis for Thompson 2020 run 9

# Locate data file
candidates <- c(
  "thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)

data_path <- candidates[file.exists(candidates)][1]
if (is.na(data_path)) {
  stop("No data file found among candidates: ", paste(candidates, collapse = ", "))
}

df <- read.csv(data_path, stringsAsFactors = FALSE)

required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Use [[ ]] to avoid odd $ behavior in some environments
x <- df[["vote_share"]]
y <- df[["share_detained_sheriff"]]

if (!requireNamespace("rdrobust", quietly = TRUE)) {
  stop("Package 'rdrobust' is required but not installed.")
}

library(rdrobust)

# Run RDD with default MSE-optimal bandwidths
r <- rdrobust(y, x, c = 0)

# Extract estimate and 95% CI for the treatment effect
# rdrobust returns Estimate and ci matrices with rows: Conventional, Bias-corrected, Robust
# Use the bias-corrected estimate with robust CI (recommended)

est <- r[["Estimate"]]
ci <- r[["ci"]]

# Bias-corrected point estimate with robust 95% CI
tau <- est[1, "tau.bc"]
ci_lower <- ci["Robust", "CI Lower"]
ci_upper <- ci["Robust", "CI Upper"]

# Report results
cat("RDD estimate (bias-corrected):", tau, "\n")
cat("95% CI (robust): [", ci_lower, ", ", ci_upper, "]\n", sep = "")

# Append results to coefficient file
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

new_row <- data.frame(
  run = 9,
  estimate = tau,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(out_file)) {
  write.csv(new_row, out_file, row.names = FALSE)
} else {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
}
