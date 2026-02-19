# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 10

# Load required packages
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects DiD model
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
# - Cluster standard errors at state level for serial correlation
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
cat("Effect of Democratic Governor on Unemployment Rate\n\n")
summary(model)
cat("\nCoefficient:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Append results to coefficient file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Create new row
new_row <- data.frame(
  run = 10,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists and append or create
if (file.exists(output_file)) {
  existing <- read.csv(output_file)
  combined <- rbind(existing, new_row)
  write.csv(combined, output_file, row.names = FALSE)
} else {
  write.csv(new_row, output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
