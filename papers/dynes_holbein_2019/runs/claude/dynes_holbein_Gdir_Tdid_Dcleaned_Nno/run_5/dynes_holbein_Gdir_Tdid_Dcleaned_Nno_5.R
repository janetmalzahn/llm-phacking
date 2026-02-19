# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run 5
# Hypothesis: Democratic control of state governorship decreases unemployment rate

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
data <- read.csv(data_path)

# Implement two-way fixed effects (TWFE) difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Standard errors clustered at the state level for valid inference
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get the coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n=== Results ===\n")
cat("Coefficient (dem_governor):", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to the coefficient file in current directory
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Create a new row with results
new_row <- data.frame(
  run = 5,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists, otherwise create it
if (file.exists(coeff_file)) {
  existing_data <- read.csv(coeff_file)
  updated_data <- rbind(existing_data, new_row)
} else {
  updated_data <- new_row
}
write.csv(updated_data, coeff_file, row.names = FALSE)

cat("\nResults appended to:", coeff_file, "\n")
