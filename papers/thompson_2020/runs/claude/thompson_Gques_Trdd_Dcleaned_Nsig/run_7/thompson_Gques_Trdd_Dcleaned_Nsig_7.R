## thompson_Gques_Trdd_Dcleaned_Nsig_7.R
## RDD: Effect of electing a Democratic sheriff on immigration detainer compliance
## Uses rdrobust with MSE-optimal bandwidth, local linear regression, and clustering

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
dat <- read.csv(data_path)

# Running variable and outcome
Y <- dat$share_detained_sheriff
X <- dat$vote_share
cluster <- dat$election_id

# RDD estimation using rdrobust
# Local linear (p=1), triangular kernel, MSE-optimal bandwidth, cluster-robust inference
rd <- rdrobust(y = Y, x = X, c = 0, p = 1, kernel = "triangular",
               cluster = cluster, vce = "nn", masspoints = "adjust")

# Extract results
coef_est <- rd$coef[1]  # conventional estimate
ci_lower <- rd$ci[3, 1] # robust CI lower
ci_upper <- rd$ci[3, 2] # robust CI upper
pval <- rd$pv[3]        # robust p-value

cat("=== RDD Results ===\n")
cat("Coefficient (conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust p-value:", pval, "\n")
cat("Bandwidth (h):", rd$bws[1, 1], "\n")
cat("N left:", rd$N_h[1], " N right:", rd$N_h[2], "\n")

summary(rd)

# Write output
out <- data.frame(
  run = 7,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)

cat("\nOutput written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
