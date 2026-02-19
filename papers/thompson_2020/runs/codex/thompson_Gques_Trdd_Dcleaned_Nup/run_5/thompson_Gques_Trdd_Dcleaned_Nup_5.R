# RDD analysis for Democratic sheriff effect on detainer compliance

suppressMessages(library(rdrobust))

# Load data
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(input_path)

# Run RDD (local linear, triangular kernel, default rdrobust settings)
res <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)

# Use robust bias-corrected estimate and CI
est <- as.numeric(res$coef["Robust", "Coeff"])
ci_lower <- as.numeric(res$ci["Robust", "CI Lower"])
ci_upper <- as.numeric(res$ci["Robust", "CI Upper"])

# Report to console
cat("RDD estimate (robust):", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 5, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
