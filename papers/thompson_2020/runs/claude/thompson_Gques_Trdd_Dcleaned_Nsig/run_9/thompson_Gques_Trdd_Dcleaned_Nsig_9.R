# Thompson 2020 RDD Replication - Run 9
# Effect of electing a Democratic sheriff on immigration detainer compliance

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Variables
Y <- df$share_detained_sheriff  # Outcome: compliance rate
X <- df$vote_share              # Running variable: Dem vote margin (centered at 0)
cluster_var <- df$election_id   # Clustering variable

# RDD using rdrobust with MSE-optimal bandwidth, local linear (p=1),
# triangular kernel, and clustering by election_id
rd_fit <- rdrobust(
  y = Y,
  x = X,
  c = 0,
  p = 1,
  kernel = "triangular",
  cluster = cluster_var,
  bwselect = "mserd",
  all = TRUE
)

# Print summary
summary(rd_fit)

# Extract results using robust bias-corrected inference
coef_est <- rd_fit$coef[1]        # Conventional point estimate
ci_lower <- rd_fit$ci[3, 1]       # Robust CI lower bound
ci_upper <- rd_fit$ci[3, 2]       # Robust CI upper bound
pval <- rd_fit$pv[3]              # Robust p-value

cat("\n=== Results ===\n")
cat("Coefficient:", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust p-value:", pval, "\n")
cat("Bandwidth (h):", rd_fit$bws[1, 1], "\n")

# Write results to CSV
out <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
