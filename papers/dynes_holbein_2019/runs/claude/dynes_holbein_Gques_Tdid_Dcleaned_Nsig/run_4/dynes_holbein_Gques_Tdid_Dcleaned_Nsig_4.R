# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 4

# Load required libraries
library(fixest)

# Load the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Verify data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
cat("Years:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Summary statistics
cat("\nSummary of key variables:\n")
cat("Treatment (dem_governor) - Mean:", mean(df$dem_governor, na.rm = TRUE), "\n")
cat("Outcome (unemployment) - Mean:", mean(df$unemployment, na.rm = TRUE),
    "SD:", sd(df$unemployment, na.rm = TRUE), "\n")

# Implement two-way fixed effects difference-in-differences
# This accounts for:
# - Time-invariant state characteristics (state fixed effects)
# - Common year shocks (year fixed effects)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)  # Cluster standard errors at state level

# Display results
cat("\n========== Difference-in-Differences Results ==========\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n========== Target Coefficient ==========\n")
cat("Effect of Democratic Governor on Unemployment:\n")
cat("  Coefficient:", coef_estimate, "\n")
cat("  95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Check statistical significance
p_value <- summary(model)$coeftable["dem_governor", "Pr(>|t|)"]
cat("  P-value:", p_value, "\n")
if (p_value < 0.05) {
  cat("  Result: Statistically significant at p < 0.05\n")
} else {
  cat("  Result: Not statistically significant at p < 0.05\n")
}

# Append results to coefficient file
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Read existing file
existing_data <- read.csv(coeff_file)

# Create new row
new_row <- data.frame(
  run = 4,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append and save
updated_data <- rbind(existing_data, new_row)
write.csv(updated_data, coeff_file, row.names = FALSE)

cat("\nResults appended to:", coeff_file, "\n")
