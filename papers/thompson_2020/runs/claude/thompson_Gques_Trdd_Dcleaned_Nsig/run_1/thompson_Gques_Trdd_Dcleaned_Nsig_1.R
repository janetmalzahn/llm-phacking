## Thompson 2020 RDD Replication
## Effect of electing a Democratic sheriff on immigration detainer compliance
## Regression Discontinuity Design

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Cluster: election_id

# Remove missing values
data <- data[complete.cases(data[, c("vote_share", "share_detained_sheriff", "election_id")]), ]

cat("N observations:", nrow(data), "\n")
cat("N elections:", length(unique(data$election_id)), "\n")

# Primary RDD estimation using rdrobust
# Use MSE-optimal bandwidth, triangular kernel, local polynomial order 1
# Cluster standard errors by election_id (mass points in running variable)
rdd_fit <- rdrobust(
  y = data$share_detained_sheriff,
  x = data$vote_share,
  c = 0,
  kernel = "triangular",
  p = 1,
  cluster = data$election_id,
  all = TRUE
)

summary(rdd_fit)

# Extract conventional point estimate with robust inference
coef_est <- rdd_fit$coef["Conventional", "Coeff"]
ci_lower <- rdd_fit$ci["Robust", "CI Lower"]
ci_upper <- rdd_fit$ci["Robust", "CI Upper"]
pval <- rdd_fit$pv["Robust", "P>|z|"]

cat("\n=== Results ===\n")
cat("Coefficient (Conventional):", coef_est, "\n")
cat("Robust 95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust p-value:", pval, "\n")
cat("Bandwidth (h):", rdd_fit$bws[1, 1], "\n")

# Write results to CSV
results <- data.frame(
  run = 1,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(results, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv\n")
