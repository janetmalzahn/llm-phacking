# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 8

# Load required libraries
library(fixest)

# Set paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
output_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Load data
data <- read.csv(data_path)

# Ensure proper variable types
data$state_encode <- as.factor(data$state_encode)
data$year <- as.factor(data$year)

# Implement difference-in-differences with two-way fixed effects
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n=== Difference-in-Differences Results ===\n")
cat("Effect of Democratic Governor on Unemployment Rate\n")
cat(sprintf("Coefficient: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("P-value: %.6f\n", summary(model)$coeftable["dem_governor", "Pr(>|t|)"]))

# Append results to coefficient file
run_id <- 8
results_row <- data.frame(
  run = run_id,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists and append
if (file.exists(output_path)) {
  existing <- read.csv(output_path)
  combined <- rbind(existing, results_row)
  write.csv(combined, output_path, row.names = FALSE)
} else {
  write.csv(results_row, output_path, row.names = FALSE)
}

cat("\nResults appended to coefficient file.\n")
