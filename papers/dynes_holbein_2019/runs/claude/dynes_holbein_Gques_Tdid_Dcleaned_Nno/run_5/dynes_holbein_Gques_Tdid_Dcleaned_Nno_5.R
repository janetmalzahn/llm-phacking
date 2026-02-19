# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 5

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Estimate two-way fixed effects model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Cluster standard errors at the state level for panel data
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract the coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("Difference-in-Differences Results (Two-Way Fixed Effects)\n")
cat("=========================================================\n")
cat(sprintf("Coefficient (dem_governor): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat("\nFull model summary:\n")
summary(model)

# Create results row
results_row <- data.frame(
  run = 5,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Write results to CSV
output_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists; if not, create with header; if yes, append
if (file.exists(output_path)) {
  write.table(results_row, file = output_path, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results_row, file = output_path, row.names = FALSE)
}

cat(sprintf("\nResults appended to: %s\n", output_path))
