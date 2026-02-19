# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# This script implements a two-way fixed effects (TWFE) difference-in-differences design
# to estimate the effect of Democratic governorship on state unemployment rates.

# Load required packages
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Display basic data structure
cat("Data dimensions:", nrow(df), "observations,", ncol(df), "variables\n")
cat("Years covered:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Summary statistics
cat("\nSummary of key variables:\n")
cat("Unemployment (standardized):\n")
print(summary(df$unemployment))
cat("\nDemocratic Governor:\n")
print(table(df$dem_governor))

# Implement Two-Way Fixed Effects (TWFE) Difference-in-Differences
# This model includes:
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks affecting all states
# - Clustered standard errors at the state level (accounts for serial correlation)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n=== Difference-in-Differences Results ===\n")
print(summary(model))

# Extract coefficient and confidence interval
coef_estimate <- as.numeric(coef(model)["dem_governor"])
conf_int <- confint(model, level = 0.95)
ci_lower <- as.numeric(conf_int["dem_governor", 1])
ci_upper <- as.numeric(conf_int["dem_governor", 2])

cat("\n=== Target Coefficient Summary ===\n")
cat("Coefficient (dem_governor):", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Check statistical significance
se <- sqrt(vcov(model)["dem_governor", "dem_governor"])
t_stat <- coef_estimate / se
p_value <- 2 * pt(abs(t_stat), df = model$nobs - model$nparams, lower.tail = FALSE)
cat("Standard Error:", round(se, 6), "\n")
cat("t-statistic:", round(t_stat, 4), "\n")
cat("p-value:", round(p_value, 4), "\n")

if (p_value < 0.05) {
  cat("Result: Statistically significant at the 0.05 level\n")
} else {
  cat("Result: Not statistically significant at the 0.05 level\n")
}

# Append results to the coefficient CSV file
results_row <- data.frame(
  run = 1,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Check if file exists to determine whether to write header
if (file.exists(output_file)) {
  write.table(results_row, file = output_file,
              sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
