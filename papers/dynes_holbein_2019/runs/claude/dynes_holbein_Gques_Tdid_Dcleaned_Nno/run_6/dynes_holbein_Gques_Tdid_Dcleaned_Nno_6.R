# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 6

# Load required libraries
library(fixest)

# Read the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects (TWFE) difference-in-differences
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
# Cluster standard errors at the state level for panel data

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("Difference-in-Differences Results:\n")
cat("==================================\n")
cat(sprintf("Coefficient (dem_governor): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
print(summary(model))

# Create results data frame with proper column names
results <- data.frame(
  run = 6,
  coefficient = as.numeric(coef_est),
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)

# Write results to CSV
output_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"
write.csv(results, output_path, row.names = FALSE)

cat(sprintf("\nResults written to: %s\n", output_path))
