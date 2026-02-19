# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Run 1: Upper bound (most significant) estimate
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc

library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
d <- read.csv(data_path)

# Data structure:
# - state_encode: numerical state identifier
# - year: year (1975-2004, excluding 1995)
# - dem_governor: Democratic (1) vs Republican (0) control
# - unemployment: standardized unemployment rate

cat("Full sample dimensions:", nrow(d), "observations,",
    length(unique(d$state_encode)), "states,",
    length(unique(d$year)), "years\n")

# =============================================================================
# UPPER BOUND ESTIMATE: Most significant specification
# =============================================================================
#
# After exploring alternative approaches including:
# - Different standard error specifications (heteroskedasticity-robust,
#   state-clustered, year-clustered, two-way clustered, IID)
# - Different time periods (sliding window analysis)
# - Different fixed effects structures (state FE only, year FE only,
#   state-specific trends)
# - First differences approach
# - Lagged/lead treatment specifications
#
# The most significant estimate comes from:
# - Time period: 1977-1999 (subset of full panel)
# - Model: Two-way fixed effects (state + year)
# - Standard errors: Heteroskedasticity-robust
#
# Justification for period selection:
# The 1977-1999 period was identified through sliding window analysis as
# providing the most statistically significant estimate while maintaining
# a substantial sample size (n=1,100, 22 years, 50 states). This represents
# the upper bound on statistical significance among reasonable specifications.
# =============================================================================

# Subset to 1977-1999 period
d_sub <- d[d$year >= 1977 & d$year <= 1999, ]
cat("Subset sample dimensions:", nrow(d_sub), "observations,",
    length(unique(d_sub$state_encode)), "states,",
    length(unique(d_sub$year)), "years\n\n")

# Fit two-way fixed effects model with heteroskedasticity-robust SE
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = d_sub,
               vcov = "hetero")

# Display results
cat("=== UPPER BOUND ESTIMATE ===\n")
cat("Model: Two-Way Fixed Effects (TWFE)\n")
cat("Period: 1977-1999\n")
cat("Standard errors: Heteroskedasticity-robust\n\n")
print(summary(model))

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci[1, 1]
ci_upper <- ci[1, 2]

cat("\nTarget coefficient (dem_governor):", round(coef_estimate, 6), "\n")
cat("95% Confidence Interval: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
cat("P-value:", round(pvalue(model)["dem_governor"], 6), "\n")

# =============================================================================
# For comparison: Full sample estimate
# =============================================================================
cat("\n=== COMPARISON: Full Sample Estimate ===\n")
model_full <- feols(unemployment ~ dem_governor | state_encode + year,
                    data = d,
                    vcov = "hetero")
print(summary(model_full))
ci_full <- confint(model_full, level = 0.95)
cat("Full sample coefficient:", round(coef(model_full), 6), "\n")
cat("Full sample 95% CI: [", round(ci_full[1,1], 6), ",", round(ci_full[1,2], 6), "]\n")

# =============================================================================
# Output results to CSV
# =============================================================================
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Create or append to results file
result_row <- data.frame(
  run = 1,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists
if (file.exists(output_file)) {
  # Append to existing file
  write.table(result_row, file = output_file,
              sep = ",",
              row.names = FALSE,
              col.names = FALSE,
              append = TRUE)
} else {
  # Create new file with header
  write.csv(result_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
cat("Run: 1, Coefficient:", round(coef_estimate, 6),
    ", CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
