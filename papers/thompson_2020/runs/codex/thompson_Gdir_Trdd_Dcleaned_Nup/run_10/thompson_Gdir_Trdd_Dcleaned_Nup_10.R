suppressPackageStartupMessages(library(rdrobust))

# Locate data
primary_path <- "./papers/thompson_2020/data/thompson_2020_data.csv"
fallback_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

data_path <- if (file.exists(primary_path)) primary_path else fallback_path
if (!file.exists(data_path)) {
  stop("Data file not found in expected locations.")
}

d <- read.csv(data_path)

# Outcome and running variable
y <- d$share_detained_sheriff
x <- d$vote_share

# Local linear RDD with triangular kernel; robust bias-corrected inference
r <- rdrobust(y, x, c = 0, p = 1, kernel = "triangular")

coef_est <- unname(r$coef["Robust", "Coeff"])
ci_low <- unname(r$ci["Robust", "CI Lower"])
ci_high <- unname(r$ci["Robust", "CI Upper"])

cat("RDD estimate (robust):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
out_row <- data.frame(run = 10, coef = coef_est, ci_lower = ci_low, ci_upper = ci_high)

if (!file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
