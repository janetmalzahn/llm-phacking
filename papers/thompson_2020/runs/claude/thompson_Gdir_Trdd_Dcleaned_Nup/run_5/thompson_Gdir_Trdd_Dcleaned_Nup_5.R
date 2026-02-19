library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable and outcome
Y <- df$share_detained_sheriff
X <- df$vote_share

# RDD estimation using rdrobust with MSE-optimal bandwidth
# Cluster standard errors at the election level
rd <- rdrobust(y = Y, x = X, c = 0, cluster = df$election_id)

# Print full summary
summary(rd)

# Extract conventional estimate and robust confidence interval
tau <- rd$coef[1]          # Conventional point estimate
ci_lower <- rd$ci[3, 1]   # Robust CI lower bound
ci_upper <- rd$ci[3, 2]   # Robust CI upper bound

cat("\n=== Results ===\n")
cat("RD Estimate (Conventional):", tau, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append result to the coefficient CSV
out_row <- data.frame(
  run = 5,
  coefficient = tau,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"

if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, sep = ",", append = TRUE,
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("Results appended to", csv_path, "\n")
