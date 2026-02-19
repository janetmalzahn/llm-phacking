# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Panel data with state and year fixed effects

# Load required packages
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure proper variable types
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Cluster standard errors at the state level (unit of treatment assignment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("\n=== Difference-in-Differences Results ===\n")
cat("Effect of Democratic Governor on Unemployment Rate\n")
cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Standard Error: %.6f\n", se(model)["dem_governor"]))

# Create output row
output_row <- data.frame(
  run = 5,
  coefficient = as.numeric(coef_est),
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)

# Write to coefficient file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists and append accordingly
if (file.exists(output_file)) {
  existing <- read.csv(output_file)
  combined <- rbind(existing, output_row)
  write.csv(combined, output_file, row.names = FALSE)
} else {
  write.csv(output_row, output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
