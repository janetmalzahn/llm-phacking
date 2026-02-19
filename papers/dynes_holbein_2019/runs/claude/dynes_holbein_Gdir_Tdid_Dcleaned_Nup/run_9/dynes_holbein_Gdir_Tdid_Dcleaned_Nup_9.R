# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nup | Run: 9

# Load required libraries
library(fixest)

# Load the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects (TWFE) difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Cluster standard errors at the state level (the unit of treatment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Print model summary
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Report results
cat("\n=== Results ===\n")
cat("Target Coefficient (dem_governor):", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ", ", round(ci_upper, 6), "]\n")

# Append results to the coefficient CSV file
results_row <- data.frame(
  run = 9,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists to determine if header is needed
if (file.exists(output_file)) {
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
