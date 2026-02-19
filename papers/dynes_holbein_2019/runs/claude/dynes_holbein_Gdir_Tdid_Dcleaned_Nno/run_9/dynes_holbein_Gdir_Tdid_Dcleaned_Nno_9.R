# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Run 9

library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
data <- read.csv(data_path)

# Implement two-way fixed effects (TWFE) difference-in-differences model
# - State fixed effects control for time-invariant state characteristics
# - Year fixed effects control for common year shocks
# - Cluster standard errors at state level to account for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("Difference-in-Differences Results:\n")
cat("==================================\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way Fixed Effects (State + Year FE)\n")
cat("Standard Errors: Clustered at State Level\n\n")
cat(sprintf("Coefficient: %.10f\n", coef_estimate))
cat(sprintf("95%% CI: [%.10f, %.10f]\n", ci_lower, ci_upper))
print(summary(model))

# Append results to coefficient CSV
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Create output row as a string to avoid column name issues
output_line <- sprintf("%d,%.16g,%.16g,%.16g", 9, coef_estimate, ci_lower, ci_upper)

# Check if file exists
if (file.exists(output_file)) {
  # Append without header
  cat(output_line, "\n", file = output_file, append = TRUE, sep = "")
} else {
  # Create new file with header
  cat("run,coefficient,ci_lower,ci_upper\n", file = output_file)
  cat(output_line, "\n", file = output_file, append = TRUE, sep = "")
}

cat("\nResults appended to:", output_file, "\n")
