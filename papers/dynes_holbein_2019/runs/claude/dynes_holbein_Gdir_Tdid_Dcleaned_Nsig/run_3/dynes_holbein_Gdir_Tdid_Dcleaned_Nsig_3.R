# Difference-in-Differences Analysis: Democratic Governor and Unemployment Rate
# State-Year Panel Data with Two-Way Fixed Effects
# Run 3

# Load required libraries
library(fixest)  # For efficient fixed effects estimation

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure proper data types
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Implement two-way fixed effects difference-in-differences
# This accounts for:
# - State fixed effects (time-invariant state characteristics)
# - Year fixed effects (common year shocks)
# Standard errors are clustered at the state level to account for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Print summary
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
conf_int <- confint(model, level = 0.95)["dem_governor", ]
lower_bound <- conf_int[1]
upper_bound <- conf_int[2]

# Print results
cat("\n=== Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat(sprintf("Coefficient: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", lower_bound, upper_bound))

# Append results to coefficient file
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Create new row with explicit column names
new_row <- data.frame(
  run = 3,
  coefficient = as.numeric(coef_estimate),
  ci_lower = as.numeric(lower_bound),
  ci_upper = as.numeric(upper_bound)
)

# Check if file exists and append or create
if (file.exists(output_file)) {
  existing_data <- read.csv(output_file)
  combined_data <- rbind(existing_data, new_row)
  write.csv(combined_data, output_file, row.names = FALSE)
} else {
  write.csv(new_row, output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
