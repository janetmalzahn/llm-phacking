# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 8

# Load required packages
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects difference-in-differences model
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
# Cluster standard errors at the state level for panel data
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("Difference-in-Differences Estimate\n")
cat("===================================\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way Fixed Effects (State + Year)\n")
cat("Standard Errors: Clustered at State Level\n\n")
summary(model)

cat("\n\nTarget Coefficient (dem_governor):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Create results dataframe
results <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Write to CSV file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"
write.csv(results, output_file, row.names = FALSE)

cat("\nResults written to:", output_file, "\n")
