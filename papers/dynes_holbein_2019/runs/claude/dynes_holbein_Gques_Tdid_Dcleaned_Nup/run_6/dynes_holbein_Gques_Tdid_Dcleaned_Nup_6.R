# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Research Question: What is the effect of Democratic control of the state governorship
# on the state-level unemployment rate within the electoral timeline?

# Load required libraries
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects difference-in-differences model
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks (e.g., national economic trends)
# - Cluster standard errors at the state level (treatment unit)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("\n=== Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way fixed effects (state + year FE)\n")
cat("Standard Errors: Clustered at state level\n\n")
cat(sprintf("Coefficient: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
output_row <- data.frame(
  run = 6,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists to determine whether to write header
if (file.exists(output_file)) {
  write.table(output_row, file = output_file, append = TRUE,
              sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
