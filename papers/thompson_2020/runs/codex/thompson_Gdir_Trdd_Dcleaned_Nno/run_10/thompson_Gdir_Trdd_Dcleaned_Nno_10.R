# RDD analysis for Thompson 2020 data

# Paths
input_path <- file.path("..", "..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
output_coeff_path <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

# Load data
raw <- read.csv(input_path, check.names = FALSE)
# Drop blank column if present
if ("" %in% names(raw)) {
  raw <- raw[, names(raw) != "", drop = FALSE]
}

# Variables
y <- raw[["share_detained_sheriff"]]
x <- raw[["vote_share"]]

# RDD estimation
suppressWarnings({
  library(rdrobust)
})

rd <- rdrobust(y, x, c = 0)

# Use robust bias-corrected estimate and robust CI
est <- as.numeric(rd$coef["Robust", 1])
ci_lower <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Robust", "CI Upper"])

# Print estimate to console
cat("RDD estimate (Robust):", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results
row <- data.frame(run = 10, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

if (!file.exists(output_coeff_path)) {
  write.table(row, output_coeff_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, output_coeff_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
