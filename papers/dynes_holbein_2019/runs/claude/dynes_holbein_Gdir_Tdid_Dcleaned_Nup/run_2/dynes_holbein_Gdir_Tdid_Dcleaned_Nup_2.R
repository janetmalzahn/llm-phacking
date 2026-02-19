# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 2

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects difference-in-differences model
# State fixed effects: control for time-invariant state characteristics
# Year fixed effects: control for common year shocks
# Cluster standard errors at the state level (unit of treatment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print summary
cat("=== Difference-in-Differences Results ===\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Treatment: Democratic Governor (1) vs Republican (0)\n")
cat("Model: Two-way fixed effects (state + year FE)\n")
cat("Standard errors: Clustered at state level\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to output CSV
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
result_row <- data.frame(
  run = 2,
  coefficient = as.numeric(coef_estimate),
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)

# Check if file exists, if so append without header, otherwise create with header
if (file.exists(output_file)) {
  write.table(result_row, output_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(result_row, output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
