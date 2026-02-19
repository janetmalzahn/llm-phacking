# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 6
#
# This script implements a standard two-way fixed effects difference-in-differences
# design to estimate the effect of Democratic gubernatorial control on state-level
# unemployment rates.

# Load required libraries
library(fixest)  # For efficient fixed effects estimation

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check data structure
cat("Data dimensions:", nrow(df), "observations,", ncol(df), "variables\n")
cat("Variables:", names(df), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Standard Difference-in-Differences with Two-Way Fixed Effects
# This is the canonical approach for panel data with:
# - State fixed effects (absorb time-invariant state characteristics)
# - Year fixed effects (absorb common year shocks)
# - Cluster standard errors at state level (account for within-state correlation)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n========================================\n")
cat("Difference-in-Differences Results\n")
cat("========================================\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- as.numeric(coef(model)["dem_governor"])
ci <- confint(model, level = 0.95)
ci_lower <- as.numeric(ci["dem_governor", 1])
ci_upper <- as.numeric(ci["dem_governor", 2])

cat("\n========================================\n")
cat("Target Coefficient: dem_governor\n")
cat("========================================\n")
cat("Estimate:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")
cat("p-value:", round(summary(model)$coeftable["dem_governor", "Pr(>|t|)"], 6), "\n")

# Append results to coefficient file
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Create result row
result <- data.frame(
  run = 6,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append to existing file (without header since file exists)
write.table(result, file = coeff_file, append = TRUE, sep = ",",
            row.names = FALSE, col.names = FALSE)

cat("\nResults appended to:", coeff_file, "\n")
