## Thompson 2020 RDD Replication - Run 5
## Effect of electing a Democratic sheriff on immigration detainer compliance
## RDD with rdrobust, clustering on election_id for mass points

library(rdrobust)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable and outcome
Y <- d$share_detained_sheriff
X <- d$vote_share
cluster <- d$election_id

# ---- Main specification: rdrobust with MSE-optimal bandwidth, clustering ----
# Use default local-linear (p=1), triangular kernel, MSE-optimal bandwidth
# Cluster standard errors at election level to account for mass points
rd_main <- rdrobust(y = Y, x = X, cluster = cluster)
summary(rd_main)

# Extract conventional estimate and robust confidence interval
# Robust CI is the recommended inference method (Calonico, Cattaneo, Titiunik 2014)
coef_est <- rd_main$coef[1]  # conventional point estimate
ci_lower <- rd_main$ci[3, 1]  # robust CI lower bound
ci_upper <- rd_main$ci[3, 2]  # robust CI upper bound

cat("\n=== Main Result ===\n")
cat("Coefficient:", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust p-value:", rd_main$pv[3], "\n")
cat("Bandwidth (h):", rd_main$bws[1, 1], "\n")
cat("N left:", rd_main$N_h[1], "N right:", rd_main$N_h[2], "\n")

# ---- Write results to CSV ----
result <- data.frame(
  run = 5,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(result, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
