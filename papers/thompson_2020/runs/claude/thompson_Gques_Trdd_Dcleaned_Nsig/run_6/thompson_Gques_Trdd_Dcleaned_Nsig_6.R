# Thompson 2020 RDD Replication - Run 6
# Effect of electing a Democratic sheriff on immigration detainer compliance
# Standard RDD using rdrobust with MSE-optimal bandwidth

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(data_path)

# Run sharp RDD with rdrobust
# - Local linear regression (p=1)
# - Triangular kernel (default)
# - MSE-optimal bandwidth selection
# - Cluster standard errors by election_id (mass points in running variable)
rd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  cluster = d$election_id,
  bwselect = "mserd"
)

print(summary(rd))

# Extract robust estimate and confidence interval (recommended inference)
coef_est <- rd$coef[1]       # conventional point estimate
ci_lower <- rd$ci["Robust", 1]
ci_upper <- rd$ci["Robust", 2]

cat("\n--- Results ---\n")
cat(sprintf("Coefficient: %.4f\n", coef_est))
cat(sprintf("Robust 95%% CI: [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("Robust p-value: %.4f\n", rd$pv[3]))
cat(sprintf("Bandwidth (h): %.3f\n", rd$bws[1, 1]))
cat(sprintf("Eff. N (left): %d, Eff. N (right): %d\n", rd$N_h[1], rd$N_h[2]))

# Write results to CSV
out <- data.frame(
  run = 6,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
