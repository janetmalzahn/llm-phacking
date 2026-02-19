# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 10

# Load required packages
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects DiD model
# - State fixed effects control for time-invariant state characteristics
# - Year fixed effects control for common year shocks
# - Cluster standard errors at the state level (unit of treatment assignment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and 95% confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("Difference-in-Differences Results\n")
cat("==================================\n")
cat(sprintf("Coefficient (dem_governor): %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat("\nFull model summary:\n")
summary(model)

# Append results to the coefficient CSV
output_row <- data.frame(
  run = 10,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists; if not, create with header; otherwise append
if (file.exists(output_file)) {
  write.table(output_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
