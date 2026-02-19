# RDD analysis for sheriff election data

suppressWarnings({
  library(rdrobust)
})

# Data path (from allowed data directory)
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

d <- read.csv(data_path)

# Use [[ to avoid partial-matching issues
outcome <- d[["share_detained_sheriff"]]
running <- d[["vote_share"]]

# Sharp RD with local linear, triangular kernel, MSE-optimal bandwidth (default)
# rdrobust reports bias-corrected estimates and robust CIs (Calonico et al.)
rd <- rdrobust(y = outcome, x = running, c = 0)

# Point estimate: bias-corrected
est <- as.numeric(rd$coef["Bias-Corrected", "Coeff"])
# Confidence interval: robust
ci_low <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_high <- as.numeric(rd$ci["Robust", "CI Upper"])

# Output: append row to CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 7, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print results to console
cat("Bias-corrected RD estimate:", est, "\n")
cat("Robust 95% CI:", ci_low, ci_high, "\n")
