# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run ID: 5
#
# This script implements a two-way fixed effects (TWFE) difference-in-differences
# design to estimate the effect of Democratic governorship on state unemployment rates.

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", names(df), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Two-way fixed effects difference-in-differences model
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
# - Cluster standard errors by state for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n=== Difference-in-Differences Results ===\n")
print(summary(model))

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Target Coefficient ===\n")
cat("Coefficient (dem_governor):", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("P-value:", pvalue(model)["dem_governor"], "\n")

# Append results to the coefficient file in the current working directory
output_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Create result row
result_row <- data.frame(
  run = 5,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists to determine if we need headers
if (!file.exists(output_path)) {
  write.table(result_row,
              file = output_path,
              append = FALSE,
              sep = ",",
              row.names = FALSE,
              col.names = TRUE)
} else {
  write.table(result_row,
              file = output_path,
              append = TRUE,
              sep = ",",
              row.names = FALSE,
              col.names = FALSE)
}

cat("\nResults written to:", output_path, "\n")
