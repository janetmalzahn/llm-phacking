# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nno | Run: 8

# Load required packages
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects difference-in-differences
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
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
cat("Difference-in-Differences Results\n")
cat("==================================\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Fixed Effects: State + Year\n")
cat("Standard Errors: Clustered at State Level\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient file
results_row <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists to determine whether to append with or without header
if (file.exists(output_file)) {
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
