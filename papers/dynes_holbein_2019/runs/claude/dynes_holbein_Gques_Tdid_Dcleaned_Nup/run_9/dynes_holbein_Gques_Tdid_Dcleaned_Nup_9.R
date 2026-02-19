# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 9

# Load required packages
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects (TWFE) difference-in-differences
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Cluster standard errors at state level (unit of treatment assignment)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("=== Difference-in-Differences Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way Fixed Effects (State + Year FE)\n")
cat("Standard Errors: Clustered at State Level\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient file
result_row <- data.frame(
  run = 9,
  coefficient = as.numeric(coef_est),
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists to determine if we need to write header
if (file.exists(output_file)) {
  write.table(result_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE, quote = FALSE)
} else {
  write.table(result_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = TRUE, quote = TRUE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
