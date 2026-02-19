# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Run 2

# Load required packages
library(fixest)

# Read the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Difference-in-differences model with two-way fixed effects (state and year)
# This accounts for time-invariant state characteristics and common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year, data = df)

# Extract the coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("Difference-in-Differences Results:\n")
cat("==================================\n")
print(summary(model))
cat("\nTarget Coefficient (dem_governor):", coef_est, "\n")
cat("95% Confidence Interval: [", ci_lower, ",", ci_upper, "]\n")

# Create results row
results_row <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Output file path (in current working directory)
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists to determine if we need to write header
if (file.exists(output_file)) {
  # Append without header
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  # Write with header
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
