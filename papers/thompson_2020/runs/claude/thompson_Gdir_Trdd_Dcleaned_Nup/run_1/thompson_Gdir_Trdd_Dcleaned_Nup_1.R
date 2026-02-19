# RDD Analysis: Effect of electing a Democratic sheriff on detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nup | Run: 1

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (Democratic vote margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democrat wins when vote_share > 0

# Estimate RDD using rdrobust with MSE-optimal bandwidth and robust bias-corrected inference
# Using default triangular kernel and local linear regression
rdd <- rdrobust(y = df$share_detained_sheriff,
                x = df$vote_share,
                c = 0,
                all = TRUE,
                vce = "hc1")

summary(rdd)

# Extract the conventional point estimate with robust confidence interval
# This follows Calonico, Cattaneo, Titiunik (2014) best practice:
# report conventional estimate with robust bias-corrected inference
coef_est <- rdd$coef[1]  # Conventional point estimate
ci_lower <- rdd$ci[3, 1]  # Robust CI lower bound
ci_upper <- rdd$ci[3, 2]  # Robust CI upper bound

cat("\n=== Results ===\n")
cat(sprintf("RDD Estimate (conventional): %.4f\n", coef_est))
cat(sprintf("Robust 95%% CI: [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth (h): %.4f\n", rdd$bws[1, 1]))
cat(sprintf("N left of cutoff: %d\n", rdd$N_h[1]))
cat(sprintf("N right of cutoff: %d\n", rdd$N_h[2]))

# Write results to CSV
output_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"

# Check if file exists to determine whether to write header
if (!file.exists(output_file)) {
  write.csv(
    data.frame(run = 1, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
    file = output_file,
    row.names = FALSE
  )
} else {
  write.table(
    data.frame(run = 1, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
    file = output_file,
    append = TRUE,
    sep = ",",
    row.names = FALSE,
    col.names = FALSE
  )
}

cat(sprintf("\nResults appended to %s\n", output_file))
