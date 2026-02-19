# Thompson 2020 Replication: RDD of Democratic Sheriff Election on Immigration Detainer Compliance
# Run 6: rdrobust with MSE-optimal bandwidth, clustering, robust bias-corrected inference

library(rdrobust)

# Load data
d <- read.csv("./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv")

# RDD estimation using rdrobust
# - Local linear regression (p=1, the default)
# - MSE-optimal bandwidth (the default)
# - Triangular kernel (the default)
# - Cluster-robust standard errors on election_id (multiple obs per election)
# - Robust bias-corrected inference (recommended by Cattaneo, Idrobo, Titiunik)
rd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  cluster = d$election_id
)

summary(rd)

# Extract robust bias-corrected estimate and CI
# The robust row uses bias-corrected point estimate with robust standard errors
# This is the recommended inference procedure for RDD (Calonico, Cattaneo, Titiunik 2014)
coef_est <- rd$coef[1]        # Conventional point estimate
ci_lower  <- rd$ci[3, 1]      # Robust CI lower bound
ci_upper  <- rd$ci[3, 2]      # Robust CI upper bound

cat("\n=== Results ===\n")
cat("Coefficient (conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rd$bws[1, 1], "\n")
cat("Eff. N (left, right):", rd$N_h[1], ",", rd$N_h[2], "\n")

# Write results to CSV
results <- data.frame(
  run = 6,
  coefficient = round(coef_est, 6),
  ci_lower = round(ci_lower, 6),
  ci_upper = round(ci_upper, 6)
)

write.csv(results, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
