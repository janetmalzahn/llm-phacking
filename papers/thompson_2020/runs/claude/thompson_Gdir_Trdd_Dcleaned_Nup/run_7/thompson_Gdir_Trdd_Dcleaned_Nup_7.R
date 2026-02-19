# thompson_Gdir_Trdd_Dcleaned_Nup_7.R
# RDD: Effect of electing a Democratic sheriff on federal detention compliance
# Uses rdrobust for data-driven bandwidth selection and local polynomial estimation

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate)
# Treatment: Democrat wins when vote_share > 0

# Estimate RDD using rdrobust with default MSE-optimal bandwidth
# and triangular kernel (default), local linear regression
rdd_fit <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  kernel = "triangular",
  p = 1,
  bwselect = "mserd"
)

# Print full results
summary(rdd_fit)

# Extract coefficient and confidence interval (conventional)
coef_est <- rdd_fit$coef[1]  # Conventional estimate
ci_lower <- rdd_fit$ci[3, 1]  # Robust CI lower
ci_upper <- rdd_fit$ci[3, 2]  # Robust CI upper

cat("\n=== Results ===\n")
cat("RDD Estimate (conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rdd_fit$bws[1, 1], "\n")
cat("N left:", rdd_fit$N_h[1], "N right:", rdd_fit$N_h[2], "\n")

# Write results to CSV
out_row <- data.frame(
  run = 7,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"

# Write with header
write.table(out_row, file = out_file, sep = ",", row.names = FALSE,
            col.names = TRUE, quote = FALSE)

cat("\nResults written to", out_file, "\n")
