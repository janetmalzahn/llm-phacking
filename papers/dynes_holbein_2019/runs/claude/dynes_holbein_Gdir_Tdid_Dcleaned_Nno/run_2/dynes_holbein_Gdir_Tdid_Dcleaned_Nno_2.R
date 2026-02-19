# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nno | Run: 2

# Load required packages
library(fixest)

# Set paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
output_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Load data
data <- read.csv(data_path)

# Difference-in-Differences with Two-Way Fixed Effects
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
# - Clustered standard errors at the state level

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
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Fixed Effects: State + Year\n")
cat("Standard Errors: Clustered by State\n\n")
cat(sprintf("Coefficient: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Create results row
results_row <- data.frame(
  run = 2,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append to coefficient file (create if doesn't exist)
if (file.exists(output_csv)) {
  write.table(results_row, file = output_csv, append = TRUE,
              sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.csv(results_row, file = output_csv, row.names = FALSE)
}

cat(sprintf("\nResults appended to: %s\n", output_csv))
