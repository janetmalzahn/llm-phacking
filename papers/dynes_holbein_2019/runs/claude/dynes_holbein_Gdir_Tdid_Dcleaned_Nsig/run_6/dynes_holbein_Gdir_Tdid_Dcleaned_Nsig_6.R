# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run 6
#
# This script implements a two-way fixed effects (TWFE) difference-in-differences
# design to estimate the effect of Democratic governorship on state unemployment rates.

# Load required packages
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects model:
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks affecting all states
# - Cluster standard errors at state level to account for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("=== Difference-in-Differences Results ===\n")
cat("Treatment: Democratic Governor (1) vs Republican Governor (0)\n")
cat("Outcome: Standardized Unemployment Rate\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient file
output_row <- data.frame(
  run = 6,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Check if file exists and append
if (file.exists(coeff_file)) {
  write.table(output_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(output_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
