# RDD analysis for Democratic sheriff effect on detention compliance

suppressPackageStartupMessages(library(rdrobust))

# Locate dataset (use specified name if present, otherwise fallback)
primary_path <- "./papers/thompson_2020/data/thompson_2020_data.csv"
fallback_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

data_path <- if (file.exists(primary_path)) primary_path else fallback_path

# Read data
# Use [[ ]] to avoid any $ partial-matching issues
thompson_data <- read.csv(data_path)

y <- thompson_data[["share_detained_sheriff"]]
x <- thompson_data[["vote_share"]]

# Sharp RD using local linear regression (default mserd bandwidth, triangular kernel)
rd_out <- rdrobust(y = y, x = x, c = 0)

# Use robust bias-corrected estimate and CI
est <- rd_out[["coef"]]["Robust", "Coeff"]
ci_low <- rd_out[["ci"]]["Robust", "CI Lower"]
ci_high <- rd_out[["ci"]]["Robust", "CI Upper"]

# Report target coefficient
cat(sprintf("RDD estimate (Robust): %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to coefficient CSV
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"
result_row <- data.frame(run = 7, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_file)) {
  write.table(result_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(result_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
