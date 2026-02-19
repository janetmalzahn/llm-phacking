# Thompson 2020 RDD Replication - Run 8
# Effect of electing a Democratic sheriff on immigration detainer compliance

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# RDD using rdrobust with clustering on election_id
# MSE-optimal bandwidth, local linear (p=1), triangular kernel, robust inference
rd <- rdrobust(
  y = data$share_detained_sheriff,
  x = data$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  bwselect = "mserd",
  cluster = data$election_id,
  all = TRUE
)

summary(rd)

# Extract conventional estimate and robust bias-corrected CI
coef_est <- rd$coef[1]  # conventional estimate
ci_lower <- rd$ci[3, 1]  # robust CI lower
ci_upper <- rd$ci[3, 2]  # robust CI upper

cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("Robust 95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth: %.4f\n", rd$bws[1, 1]))

# Write output
out <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("Results written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
