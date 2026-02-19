# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nno | Run: 1

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects difference-in-differences
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display model summary
summary(model)

# Extract the coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("\n=== Results ===\n")
cat("Treatment: dem_governor (Democratic Governor)\n")
cat("Outcome: unemployment (standardized unemployment rate)\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to the coefficient CSV file
results_row <- data.frame(
  run = 1,
  coefficient = as.numeric(coef_estimate),
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists to determine if we need headers
if (file.exists(output_file)) {
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
