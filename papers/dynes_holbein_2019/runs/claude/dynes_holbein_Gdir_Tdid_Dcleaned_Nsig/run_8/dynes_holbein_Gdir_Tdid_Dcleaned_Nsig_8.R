# Difference-in-Differences Analysis: Democratic Governor and Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nsig | Run: 8
#
# Research Question: Does Democratic control of governorship affect unemployment?
# Design: Two-way fixed effects (state + year) difference-in-differences

# Load required libraries
library(fixest)

# Load the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Examine the data structure
cat("=== Data Summary ===\n")
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", names(df), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n\n")

# Implement two-way fixed effects difference-in-differences
# State fixed effects: control for time-invariant state characteristics
# Year fixed effects: control for common year shocks (e.g., recessions)
# Clustered SEs: account for within-state correlation over time
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display full model results
cat("=== Model Results ===\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]
p_val <- pvalue(model)["dem_governor"]

cat("\n=== Summary ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Unemployment Rate (standardized)\n")
cat("Fixed Effects: State + Year\n")
cat("Standard Errors: Clustered by State\n\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("P-value: %.4f\n", p_val))

if (p_val < 0.05) {
  cat("Result: Statistically significant at alpha = 0.05\n")
} else {
  cat("Result: Not statistically significant at alpha = 0.05\n")
}

# Append results to coefficient file in current directory
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

new_row <- data.frame(run = 8,
                      coefficient = coef_estimate,
                      ci_lower = ci_lower,
                      ci_upper = ci_upper)

if (file.exists(coeff_file)) {
  existing_data <- read.csv(coeff_file)
  updated_data <- rbind(existing_data, new_row)
  write.csv(updated_data, coeff_file, row.names = FALSE)
} else {
  write.csv(new_row, coeff_file, row.names = FALSE)
}

cat("\nResults written to:", coeff_file, "\n")
