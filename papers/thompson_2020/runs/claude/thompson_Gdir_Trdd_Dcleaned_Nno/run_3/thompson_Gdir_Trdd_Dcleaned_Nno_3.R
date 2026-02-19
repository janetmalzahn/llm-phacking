## thompson_Gdir_Trdd_Dcleaned_Nno_3.R
## Regression Discontinuity Design: Effect of electing a Democratic sheriff
## on compliance with federal detention requests.
##
## Running variable: vote_share (Democratic vote margin, centered at 0)
## Outcome: share_detained_sheriff (compliance rate with federal detention requests)
## Cutoff: 0 (Democrat wins when vote_share > 0)

library(rdrobust)

# ---------- Load data ----------
data_path <- file.path(
  "./papers/thompson_2020/data",
  "thompson_2020_clean_clear_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---------- Inspect data ----------
cat("Dimensions:", nrow(df), "x", ncol(df), "\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
summary(df[, c("vote_share", "share_detained_sheriff")])

# ---------- RDD estimation using rdrobust ----------
# Use local-polynomial RD estimation with robust bias-corrected inference.
# Default: triangular kernel, MSE-optimal bandwidth, local linear fit.
rd_fit <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0
)

# Print full summary
summary(rd_fit)

# ---------- Extract results ----------
# Use the conventional point estimate with the robust confidence interval
coef_est <- rd_fit$coef["Conventional", "Coeff"]
ci_lower <- rd_fit$ci["Robust", "CI Lower"]
ci_upper <- rd_fit$ci["Robust", "CI Upper"]

cat("\n--- RDD Results ---\n")
cat("Estimated coefficient (Conventional):", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Write results to CSV ----------
results_row <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_csv <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

if (file.exists(output_csv)) {
  # Append without header
  write.table(results_row, file = output_csv, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  # Write with header
  write.csv(results_row, file = output_csv, row.names = FALSE)
}

cat("Results appended to", output_csv, "\n")
