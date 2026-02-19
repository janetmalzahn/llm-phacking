# RDD analysis for Thompson 2020 - Run 9

suppressPackageStartupMessages(library(rdrobust))

# Data path (use requested file if present; otherwise fall back to available clean dataset)
base_dir <- "./papers/thompson_2020/data"
preferred_path <- file.path(base_dir, "thompson_2020_data.csv")
fallback_path <- file.path(base_dir, "thompson_2020_clean_clear_data.csv")

data_path <- if (file.exists(preferred_path)) preferred_path else fallback_path

# Load data
d <- read.csv(data_path)

# Keep complete cases for running variable and outcome
d <- d[is.finite(d$vote_share) & is.finite(d$share_detained_sheriff), ]

# RDD: local linear with triangular kernel; rdrobust default bandwidth (mserd)
rd <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)

# Use robust bias-corrected estimate and robust CI (standard in RD)
coef_robust <- as.numeric(rd$coef["Robust", "Coeff"])
ci_lower <- as.numeric(rd$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(rd$ci["Robust", "CI Upper"])

# Print result to console
cat("RDD robust estimate:", coef_robust, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_csv <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 9, estimate = coef_robust, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
