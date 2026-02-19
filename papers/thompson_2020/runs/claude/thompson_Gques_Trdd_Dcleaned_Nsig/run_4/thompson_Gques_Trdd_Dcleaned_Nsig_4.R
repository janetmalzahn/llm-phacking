## Thompson 2020 RDD Replication - Run 4
## Effect of electing a Democratic sheriff on immigration detainer compliance
## RDD using rdrobust with clustering on election_id

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(data_path)

# Running variable and outcome
Y <- d$share_detained_sheriff
X <- d$vote_share
cluster <- d$election_id

# Main RDD estimation using rdrobust
# Use MSE-optimal bandwidth, local polynomial of order 2,
# triangular kernel, with clustering on election_id
# and robust bias-corrected inference
rd_fit <- rdrobust(
  y = Y,
  x = X,
  c = 0,
  p = 2,
  kernel = "triangular",
  cluster = cluster,
  bwselect = "mserd",
  all = TRUE
)

# Print full summary
summary(rd_fit)

# Extract robust bias-corrected estimate and CI
coef_est <- rd_fit$coef["Bias-Corrected", ]
ci_lower <- rd_fit$ci["Robust", "CI Lower"]
ci_upper <- rd_fit$ci["Robust", "CI Upper"]
pval <- rd_fit$pv["Robust", ]

cat("\n--- Results ---\n")
cat("Coefficient (bias-corrected):", coef_est, "\n")
cat("95% CI (robust):", ci_lower, "to", ci_upper, "\n")
cat("p-value (robust):", pval, "\n")
cat("Bandwidth (h):", rd_fit$bws[1, 1], "\n")

# Write results to CSV
out <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
