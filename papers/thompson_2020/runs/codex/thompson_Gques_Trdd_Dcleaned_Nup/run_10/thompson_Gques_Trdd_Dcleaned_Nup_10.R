# RDD analysis for Thompson 2020 - Run 10

suppressPackageStartupMessages({
  library(rdrobust)
})

# Locate dataset
preferred_path <- file.path("./papers/thompson_2020/data", "thompson_2020_data.csv")
fallback_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")

if (file.exists(preferred_path)) {
  data_path <- preferred_path
} else if (file.exists(fallback_path)) {
  data_path <- fallback_path
} else {
  stop("Dataset not found in expected locations.")
}

d <- read.csv(data_path)

# Extract variables safely
x <- d[["vote_share"]]
y <- d[["share_detained_sheriff"]]

# Sharp RD using local linear with MSE-optimal bandwidth
res <- rdrobust(y = y, x = x, c = 0, p = 1, kernel = "triangular", bwselect = "mserd")

# Use bias-corrected point estimate and robust CI (current best practice)
coef_bc <- as.numeric(res[["coef"]]["Bias-Corrected", 1])
ci_rb <- res[["ci"]]["Robust", ]
ci_lower <- as.numeric(ci_rb[1])
ci_upper <- as.numeric(ci_rb[2])

# Append results
out_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
row <- data.frame(run_id = 10, estimate = coef_bc, ci_lower = ci_lower, ci_upper = ci_upper)

if (!file.exists(out_path)) {
  write.csv(row, out_path, row.names = FALSE)
} else {
  # Append without headers
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print key result
cat("RDD estimate (bias-corrected):", coef_bc, "\n")
cat("Robust 95% CI:", ci_lower, ",", ci_upper, "\n")
