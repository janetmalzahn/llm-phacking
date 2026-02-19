# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 7

# Load required packages
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects (TWFE) difference-in-differences
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
# Cluster standard errors at the state level (unit of treatment variation)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("=== Difference-in-Differences Results ===\n")
cat("Effect of Democratic Governor on Unemployment (standardized)\n\n")
summary(model)
cat("\n")
cat("Coefficient:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ", ", round(ci_upper, 6), "]\n")

# Append results to the coefficient CSV file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"
result_row <- data.frame(
  run = 7,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists, if not create with header
if (!file.exists(output_file)) {
  write.csv(result_row, output_file, row.names = FALSE)
} else {
  # Append without header
  write.table(result_row, output_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
}

cat("\nResults appended to:", output_file, "\n")
