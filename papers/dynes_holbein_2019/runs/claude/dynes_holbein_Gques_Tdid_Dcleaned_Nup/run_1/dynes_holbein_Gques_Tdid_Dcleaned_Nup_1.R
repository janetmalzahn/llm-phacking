# Difference-in-Differences Analysis: Effect of Democratic Governor on State Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 1

# Load required packages
library(fixest)

# Load the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check data structure
cat("Data dimensions:", nrow(df), "observations,", ncol(df), "variables\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Convert identifiers to factors for fixed effects
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Standard errors are clustered at the state level (the treatment unit)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n========== Difference-in-Differences Results ==========\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n========== Target Coefficient ==========\n")
cat("Treatment: Democratic control of governorship (dem_governor)\n")
cat("Outcome: Standardized unemployment rate\n")
cat("Coefficient estimate:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
cat("Standard error:", round(summary(model)$se["dem_governor"], 6), "\n")
cat("p-value:", summary(model)$coeftable["dem_governor", "Pr(>|t|)"], "\n")

# Write results to coefficient file (in current working directory)
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Create output row: run_id, coefficient, ci_lower, ci_upper
output_row <- data.frame(
  run = 1,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists; if so, append; otherwise create with header
if (file.exists(coeff_file)) {
  write.table(output_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(output_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
