# RDD analysis: Effect of electing a Democratic sheriff on federal detention compliance
# Using rdrobust for data-driven bandwidth selection and bias-corrected inference

library(rdrobust)

# Load data
data_path <- "../../../data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, 0 = threshold)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: electing a Democratic sheriff (vote_share > 0)

# Run RDD using rdrobust with default settings:
# - Local linear regression (p = 1)
# - MSE-optimal bandwidth (bwselect = "mserd")
# - Triangular kernel
# - Cluster-robust standard errors by election_id (multiple obs per election)
rdd <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  cluster = df$election_id
)

summary(rdd)

# Extract the robust bias-corrected estimate and confidence interval
coef_est <- rdd$coef["Robust", ]
ci_lower <- rdd$ci["Robust", "CI Lower"]
ci_upper <- rdd$ci["Robust", "CI Upper"]

cat("\n=== RDD Results ===\n")
cat(sprintf("Coefficient (Robust): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth: %.4f\n", rdd$bws[1, 1]))

# Write results to CSV
results <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(results, "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv\n")
