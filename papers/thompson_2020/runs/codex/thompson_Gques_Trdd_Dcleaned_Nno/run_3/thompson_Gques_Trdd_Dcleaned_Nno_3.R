# RDD analysis for sheriff elections

options(scipen = 999)

# Data paths (prefer the requested filename if present)
data_path_primary <- "./papers/thompson_2020/data/thompson_2020_data.csv"
data_path_fallback <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

data_path <- if (file.exists(data_path_primary)) data_path_primary else data_path_fallback

if (!file.exists(data_path)) {
  stop("Data file not found in allowed data directory.")
}

# Load data
df <- read.csv(data_path, stringsAsFactors = FALSE)

# Extract running and outcome variables
x <- df[["vote_share"]]
y <- df[["share_detained_sheriff"]]

if (is.null(x) || is.null(y)) {
  stop("Required columns not found: vote_share and share_detained_sheriff")
}

# Run RDD using rdrobust
suppressMessages(library(rdrobust))

rd <- rdrobust(y, x, c = 0)

# Use robust bias-corrected estimate and CI
coef_mat <- rd[["coef"]]
ci_mat <- rd[["ci"]]

est <- as.numeric(coef_mat["Robust", "Coeff"])
ci_low <- as.numeric(ci_mat["Robust", "CI Lower"])
ci_high <- as.numeric(ci_mat["Robust", "CI Upper"])

# Report results
cat("RDD estimate (Robust):", est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append results to coefficient file
out_path <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
out_row <- data.frame(run_id = 3, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
}
