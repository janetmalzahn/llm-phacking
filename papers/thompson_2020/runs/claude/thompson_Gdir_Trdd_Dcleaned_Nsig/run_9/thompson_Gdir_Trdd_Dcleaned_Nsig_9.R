# RDD Analysis: Effect of electing a Democratic sheriff on detention compliance
# Thompson (2020) replication
# Run 9

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
df <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff wins when vote_share > 0

# Standard RDD using rdrobust with data-driven (MSE-optimal) bandwidth selection
rdd_result <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  kernel = "triangular",
  bwselect = "mserd",
  cluster = df$election_id
)

# Print summary
summary(rdd_result)

# Extract coefficient and confidence interval (conventional)
coef_est <- rdd_result$coef[1]  # Conventional estimate
ci_lower <- rdd_result$ci[1, 1]  # Lower bound of conventional CI
ci_upper <- rdd_result$ci[1, 2]  # Upper bound of conventional CI

cat("\n=== Results ===\n")
cat(sprintf("RDD Estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth: %.4f\n", rdd_result$bws[1, 1]))

# Write results to coefficient CSV
results_row <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"
write.csv(results_row, output_file, row.names = FALSE)
cat(sprintf("\nResults written to %s\n", output_file))
