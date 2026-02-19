# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nup | Run: 3

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Cluster standard errors at the state level (unit of treatment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("=== Difference-in-Differences Results ===\n")
cat("Model: Two-way fixed effects (State + Year FE)\n")
cat("Standard errors: Clustered at state level\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient (dem_governor): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Create results row
results_row <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append to coefficient file
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

if (file.exists(coeff_file)) {
  # Append without header
  write.table(results_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  # Create new file with header
  write.csv(results_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
