# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nno | Run: 7

# Load required packages
library(fixest)

# Read the data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Implement difference-in-differences with two-way fixed effects
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
# Cluster standard errors at the state level for panel data

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient estimate
coef_estimate <- coef(model)["dem_governor"]

# Get 95% confidence interval
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n=== Difference-in-Differences Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Fixed Effects: State + Year\n")
cat("Standard Errors: Clustered by State\n\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient file
results_row <- data.frame(
  run = 7,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists and append accordingly
if (file.exists(output_file)) {
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
