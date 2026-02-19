suppressMessages(library(rdrobust))

# Resolve data path (prefer requested name if present)
base_data_dir <- file.path("..", "..", "..", "..", "data")
path_primary <- file.path(base_data_dir, "thompson_2020_data.csv")
path_fallback <- file.path(base_data_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(path_primary)) {
  data_path <- path_primary
} else if (file.exists(path_fallback)) {
  data_path <- path_fallback
} else {
  stop("Data file not found in data directory.")
}

df <- read.csv(data_path)

# Required variables
x <- df[["vote_share"]]
y <- df[["share_detained_sheriff"]]

# Sharp RD using local linear regression with MSE-optimal bandwidth
fit <- rdrobust(y, x, c = 0)

# Bias-corrected point estimate with robust confidence interval
coef_est <- as.numeric(fit$coef["Robust", "Coeff"])
ci_lower <- as.numeric(fit$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(fit$ci["Robust", "CI Upper"])

# Print results for visibility when running the script
cat("RDD estimate (Robust):", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(run = 8, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
write.table(row_out, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
