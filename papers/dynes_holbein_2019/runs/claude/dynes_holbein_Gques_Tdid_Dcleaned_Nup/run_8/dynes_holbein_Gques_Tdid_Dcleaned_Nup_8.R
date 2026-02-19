# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 8

# Load required packages
library(fixest)

# Read the data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Two-way fixed effects difference-in-differences model
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
# Cluster standard errors at the state level (unit of treatment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract results
coef_estimate <- coef(model)["dem_governor"]
conf_int <- confint(model, level = 0.95)
ci_lower <- conf_int["dem_governor", 1]
ci_upper <- conf_int["dem_governor", 2]

# Print results
cat("=== Two-Way Fixed Effects Difference-in-Differences Results ===\n\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate (unemployment)\n\n")
summary(model)
cat("\n")
cat("Coefficient Estimate:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ", ", round(ci_upper, 6), "]\n")

# Append results to the output CSV
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"
results_row <- data.frame(
  run = 8,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists; if so, append without header; if not, create with header
if (file.exists(output_file)) {
  write.table(results_row, file = output_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
