# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# State-Year Panel Data Analysis
# Run ID: 10

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure proper data types
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Implement difference-in-differences with two-way fixed effects
# State fixed effects: control for time-invariant state characteristics
# Year fixed effects: control for common year shocks
# This is the standard approach for state-year panel data

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_estimate <- as.numeric(coef(model)["dem_governor"])
conf_int <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- as.numeric(conf_int[1])
ci_upper <- as.numeric(conf_int[2])

# Print results
cat("\n=== Difference-in-Differences Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way Fixed Effects (State + Year)\n")
cat("Standard Errors: Clustered by State\n")
cat("\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat("\n")

# Append results to coefficient file
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Create data frame with results
results_row <- data.frame(
  run = 10,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists; if not, create with header; if yes, append
if (file.exists(output_file)) {
  write.table(results_row, output_file,
              sep = ",",
              row.names = FALSE,
              col.names = FALSE,
              append = TRUE)
} else {
  write.csv(results_row, output_file, row.names = FALSE)
}

cat(sprintf("Results appended to %s\n", output_file))
