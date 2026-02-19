# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Run 6

# Load required libraries
library(fixest)

# Read the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
data <- read.csv(data_path)

# Implement difference-in-differences with two-way fixed effects
# State fixed effects: account for time-invariant state characteristics
# Year fixed effects: account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("=== Difference-in-Differences Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Unemployment Rate (standardized)\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient: %.10f\n", coef_estimate))
cat(sprintf("95%% CI: [%.10f, %.10f]\n", ci_lower, ci_upper))

# Append results to the coefficient CSV file
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(
  run = 6,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Read existing file and append
existing_data <- read.csv(coeff_file)
updated_data <- rbind(existing_data, new_row)
write.csv(updated_data, coeff_file, row.names = FALSE)

cat("\nResults appended to:", coeff_file, "\n")
