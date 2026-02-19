# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 9
#
# This script implements a standard two-way fixed effects (TWFE) difference-in-differences
# design to estimate the effect of Democratic control of the governorship on state-level
# unemployment rates.

# Load required libraries
library(fixest)

# Set paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Load data
data <- read.csv(data_path)

# Examine data structure
cat("Data dimensions:", nrow(data), "rows,", ncol(data), "columns\n")
cat("Variables:", paste(names(data), collapse = ", "), "\n")
cat("Year range:", min(data$year), "-", max(data$year), "\n")
cat("Number of states:", length(unique(data$state_encode)), "\n")

# Check for missing values
cat("\nMissing values:\n")
print(sapply(data, function(x) sum(is.na(x))))

# Remove any rows with missing values in key variables
data_complete <- data[complete.cases(data[, c("unemployment", "dem_governor", "state_encode", "year")]), ]
cat("\nComplete cases:", nrow(data_complete), "\n")

# Implement two-way fixed effects difference-in-differences model
# This accounts for:
# - Time-invariant state characteristics (state fixed effects)
# - Common year shocks (year fixed effects)
# Standard errors clustered at the state level

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data_complete,
               cluster = ~state_encode)

# Display results
cat("\n=== Difference-in-Differences Results ===\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Target Coefficient: dem_governor ===\n")
cat("Coefficient:", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Statistical significance check
pval <- pvalue(model)["dem_governor"]
cat("P-value:", pval, "\n")
if (pval < 0.05) {
  cat("Result: Statistically significant at 5% level\n")
} else {
  cat("Result: Not statistically significant at 5% level\n")
}

# Append results to coefficient file
new_row <- data.frame(
  run = 9,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists and append
if (file.exists(coeff_file)) {
  existing_data <- read.csv(coeff_file)
  # Remove any existing run 9 entries to avoid duplicates
  existing_data <- existing_data[existing_data$run != 9, ]
  combined_data <- rbind(existing_data, new_row)
  write.csv(combined_data, coeff_file, row.names = FALSE)
} else {
  write.csv(new_row, coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
