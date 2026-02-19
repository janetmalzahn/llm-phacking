## RDD: Effect of electing a Democratic sheriff on immigration detainer compliance
## Thompson (2020) replication - Run 10

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
d <- read.csv(data_path)

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Cluster: election_id (mass points in running variable)

# Primary specification: rdrobust with MSE-optimal bandwidth,
# triangular kernel, local linear (p=1), cluster on election_id,
# robust bias-corrected inference (default)
rd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  p = 1,
  kernel = "triangular",
  bwselect = "mserd",
  cluster = d$election_id,
  all = TRUE
)

cat("=== Primary RDD Specification ===\n")
summary(rd)

# Extract the conventional point estimate and robust bias-corrected CI
# Following best practices (Cattaneo, Idrobo, Titiunik 2020):
# report conventional point estimate with robust bias-corrected CI
coef_est <- rd$coef["Conventional", ]
ci_lower <- rd$ci["Robust", "CI Lower"]
ci_upper <- rd$ci["Robust", "CI Upper"]

cat("\n=== Results ===\n")
cat("Conventional estimate:", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rd$bws["h", "left"], rd$bws["h", "right"], "\n")
cat("Effective N (left/right):", rd$N_h[1], rd$N_h[2], "\n")

# Write coefficient to CSV
out <- data.frame(
  run = 10,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.csv(out, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)

cat("\nCoefficient file written.\n")
