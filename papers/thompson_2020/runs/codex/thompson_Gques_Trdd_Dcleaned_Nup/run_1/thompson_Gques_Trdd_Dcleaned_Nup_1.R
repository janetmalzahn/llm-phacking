# RDD analysis for Thompson 2020 sheriff elections

suppressPackageStartupMessages({
  library(rdrobust)
})

# Data path handling
base_dir <- "./papers/thompson_2020/data"
primary_path <- file.path(base_dir, "thompson_2020_data.csv")
fallback_path <- file.path(base_dir, "thompson_2020_clean_clear_data.csv")

data_path <- if (file.exists(primary_path)) primary_path else fallback_path
if (!file.exists(data_path)) {
  stop("Data file not found in data directory.")
}
if (data_path == fallback_path) {
  message("Primary dataset not found. Using fallback: ", basename(fallback_path))
}

# Load data
D <- read.csv(data_path)

# Extract variables with explicit indexing to avoid partial matching
x <- as.numeric(D[["vote_share"]])
y <- as.numeric(D[["share_detained_sheriff"]])

# Drop missing values
keep <- is.finite(x) & is.finite(y)
x <- x[keep]
y <- y[keep]

# Run RD with default rdrobust settings (local linear, triangular, mserd)
res <- rdrobust(y = y, x = x, c = 0)

# Use robust bias-corrected estimate and CI (standard in RD practice)
coef_hat <- as.numeric(res$coef["Robust", "Coeff"])
ci_lower <- as.numeric(res$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(res$ci["Robust", "CI Upper"])

# Report to console
cat("RDD estimate (Robust):", coef_hat, "\n")
cat("95% CI:", ci_lower, "to", ci_upper, "\n")

# Append results to CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(1, coef_hat, ci_lower, ci_upper)
write.table(
  row_out,
  file = out_path,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = file.exists(out_path)
)
