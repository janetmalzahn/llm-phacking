# thompson_Gdir_Trdd_Dcleaned_Nno_2.R
# RDD: Effect of electing a Democratic sheriff on federal detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nno | Run: 2

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
df <- read.csv(data_path)

# Running variable and outcome
Y <- df$share_detained_sheriff
X <- df$vote_share

# Estimate RDD using rdrobust (local polynomial, robust bias-corrected CI)
rd_fit <- rdrobust(y = Y, x = X, c = 0)

# Extract coefficient and robust confidence interval
coef_est <- rd_fit$coef[1]  # Conventional estimate
ci_lower <- rd_fit$ci[3, 1]  # Robust CI lower bound
ci_upper <- rd_fit$ci[3, 2]  # Robust CI upper bound

cat("RDD Estimate (Conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
summary(rd_fit)

# Append results to coefficient CSV
coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"
result_row <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append (create with header if file doesn't exist)
if (file.exists(coeff_file)) {
  write.table(result_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = coeff_file, row.names = FALSE)
}

cat("Results written to", coeff_file, "\n")
