# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 3

# Load required libraries
library(fixest)

# Set working directory
setwd("./papers/dynes_holbein_2019/runs/dynes_holbein_Gques_Tdid_Dcleaned_Nno/run_3")

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check the data structure
cat("Data dimensions:", dim(df), "\n")
cat("Variables:", names(df), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Year range:", range(df$year), "\n")

# Difference-in-Differences with Two-Way Fixed Effects
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
# - Cluster standard errors at the state level for panel data

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Results ===\n")
cat("Treatment variable: dem_governor (Democratic Governor)\n")
cat("Outcome variable: unemployment (standardized)\n")
cat("Model: Two-Way Fixed Effects (State + Year FE)\n")
cat("Standard errors: Clustered at state level\n\n")
cat("Estimated coefficient:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Prepare results for output
results_row <- data.frame(
  run = 3,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Path to the coefficient CSV file
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists and append or create
if (file.exists(coeff_file)) {
  # Append to existing file
  write.table(results_row, file = coeff_file,
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  # Create new file with header
  write.csv(results_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
