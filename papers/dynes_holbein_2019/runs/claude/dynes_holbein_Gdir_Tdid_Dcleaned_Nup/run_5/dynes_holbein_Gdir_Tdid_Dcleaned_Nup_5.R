# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nup | Run: 5

# Load required packages
library(fixest)

# Read the data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Implement two-way fixed effects (TWFE) difference-in-differences
# - State fixed effects account for time-invariant state characteristics
# - Year fixed effects account for common year shocks
# - Cluster standard errors at the state level (unit of treatment)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~ state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n=== Results ===\n")
cat("Coefficient (dem_governor):", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ", ", round(ci_upper, 6), "]\n")

# Append results to the coefficient CSV file
result_row <- data.frame(
  run = 5,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists and append or create accordingly
if (file.exists(output_file)) {
  write.table(result_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
