## Thompson 2020 RDD Replication - Run 10
## Effect of electing a Democratic sheriff on immigration detainer compliance
## Regression Discontinuity Design using rdrobust

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Variables
Y <- data$share_detained_sheriff
X <- data$vote_share
cluster <- data$election_id

# --------------------------------------------------------------------------
# Primary specification: rdrobust with MSE-optimal bandwidth, triangular kernel,
# local polynomial order 1, cluster-robust inference
# --------------------------------------------------------------------------
rd_main <- rdrobust(
  y = Y,
  x = X,
  c = 0,
  p = 1,
  kernel = "triangular",
  cluster = cluster,
  bwselect = "mserd",
  all = TRUE
)
summary(rd_main)

# Extract results from primary specification (robust bias-corrected inference)
coef_main <- rd_main$coef["Conventional", ]
ci_main_robust <- rd_main$ci["Robust", ]
pval_main <- rd_main$pv["Robust", ]

cat("\n=== Primary Specification (p=1, MSE-optimal BW) ===\n")
cat("Coefficient:", coef_main, "\n")
cat("Robust 95% CI: [", ci_main_robust[1], ",", ci_main_robust[2], "]\n")
cat("Robust p-value:", pval_main, "\n")
cat("Bandwidth (h):", rd_main$bws[1, 1], "\n")

# --------------------------------------------------------------------------
# Report results
# --------------------------------------------------------------------------
estimate <- coef_main
ci_lower <- ci_main_robust[1]
ci_upper <- ci_main_robust[2]

cat("\n=== Final Results ===\n")
cat("Estimate:", estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# --------------------------------------------------------------------------
# Write output to CSV
# --------------------------------------------------------------------------
out <- data.frame(
  run = 10,
  estimate = estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.table(
  out,
  file = "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv",
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists("thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv"),
  append = file.exists("thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv")
)

cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
