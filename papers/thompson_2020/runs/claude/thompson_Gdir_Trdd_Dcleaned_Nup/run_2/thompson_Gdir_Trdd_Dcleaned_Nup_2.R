# RDD Analysis: Effect of electing a Democratic sheriff on federal detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nup | Run: 2

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic vote margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff wins when vote_share > 0

# Estimate RDD using rdrobust with MSE-optimal bandwidth
# Cluster standard errors at the election level since there are multiple
# observations (detention requests) per election
rdd_fit <- rdrobust(y = data$share_detained_sheriff,
                    x = data$vote_share,
                    c = 0,
                    cluster = data$election_id)

# Print summary
summary(rdd_fit)

# Extract coefficient and confidence interval
# Use conventional point estimate with robust confidence interval
# (standard practice per Calonico, Cattaneo, and Titiunik)
coef_est <- rdd_fit$coef[1]  # Conventional estimate
ci_lower <- rdd_fit$ci[3, 1]  # Robust CI lower bound
ci_upper <- rdd_fit$ci[3, 2]  # Robust CI upper bound

cat("\n=== Results ===\n")
cat("RDD Coefficient (Conventional):", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")

# Write results to CSV
output_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"

# Create file with header if it doesn't exist, otherwise append
if (!file.exists(output_file)) {
  write.csv(
    data.frame(run = 2, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
    file = output_file,
    row.names = FALSE
  )
} else {
  write.table(
    data.frame(run = 2, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
    file = output_file,
    append = TRUE,
    sep = ",",
    row.names = FALSE,
    col.names = FALSE
  )
}

cat("Results appended to", output_file, "\n")
