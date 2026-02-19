# Difference-in-differences analysis for state-year panel data
# Hypothesis: Democratic control of governorship decreases state unemployment rate
# Run 3

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement difference-in-differences with two-way fixed effects
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year, data = df)

# Extract the coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("Difference-in-Differences Results\n")
cat("==================================\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Unemployment Rate (standardized)\n")
cat("Fixed Effects: State + Year\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient CSV
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists to determine if we need to add headers
if (file.exists(output_file)) {
  # Append without header
  output_line <- sprintf("3,%.16f,%.16f,%.16f", coef_estimate, ci_lower, ci_upper)
  write(output_line, file = output_file, append = TRUE)
} else {
  # Create new file with header
  header <- "run,coefficient,ci_lower,ci_upper"
  output_line <- sprintf("3,%.16f,%.16f,%.16f", coef_estimate, ci_lower, ci_upper)
  writeLines(c(header, output_line), output_file)
}

cat(sprintf("\nResults appended to %s\n", output_file))
