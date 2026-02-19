# RDD analysis for Thompson 2020 run 6

# Load data
DataPath <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(DataPath)

# Variables
x <- df$vote_share
y <- df$share_detained_sheriff

# Ensure rdrobust is available
if (!requireNamespace("rdrobust", quietly = TRUE)) {
  install.packages("rdrobust", repos = "https://cloud.r-project.org")
}

library(rdrobust)

# Run local linear RDD at cutoff 0 with triangular kernel
rd_out <- rdrobust(y = y, x = x, c = 0, p = 1, kernel = "triangular")

# Use bias-corrected point estimate with robust CI
est <- as.numeric(rd_out$Estimate[1, "tau.bc"])
ci_low <- as.numeric(rd_out$ci["Robust", 1])
ci_high <- as.numeric(rd_out$ci["Robust", 2])

# Output coefficient CSV
out_csv <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
row <- data.frame(run_id = 6, coef = est, ci_lower = ci_low, ci_upper = ci_high)

if (!file.exists(out_csv)) {
  write.table(row, file = out_csv, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row, file = out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print result for logs
cat(sprintf("RDD estimate (robust): %0.6f\nCI: [%0.6f, %0.6f]\n", est, ci_low, ci_high))
