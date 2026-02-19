# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nno | Run: 10

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year, data = df)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("Difference-in-Differences Estimation Results\n")
cat("=============================================\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way Fixed Effects (State + Year FE)\n\n")
cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
summary(model)

# Create output row
output_row <- data.frame(
  run_id = 10,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append to coefficient CSV file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists to determine if we need headers
if (file.exists(output_file)) {
  write.table(output_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
