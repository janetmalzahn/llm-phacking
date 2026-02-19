# RDD analysis for Thompson 2020 (Run 9)

suppressPackageStartupMessages({
  library(rdrobust)
})

# Data path (only readable source per instructions)
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found at: ", data_path)
}

# Load data
DF <- read.csv(data_path)

# RDD estimation
rdd_fit <- rdrobust(
  y = DF$share_detained_sheriff,
  x = DF$vote_share,
  kernel = "triangular"
)

# Extract robust estimate and CI
est <- as.numeric(rdd_fit$coef["Robust", "Coeff"])
ci_low <- as.numeric(rdd_fit$ci["Robust", "CI Lower"])
ci_high <- as.numeric(rdd_fit$ci["Robust", "CI Upper"])

# Report to console
cat("RDD estimate (Robust):", est, "\n")
cat("95% CI (Robust): [", ci_low, ", ", ci_high, "]\n", sep = "")

# Append results to CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
row <- data.frame(
  run_id = 9,
  estimate = est,
  ci_lower = ci_low,
  ci_upper = ci_high
)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
