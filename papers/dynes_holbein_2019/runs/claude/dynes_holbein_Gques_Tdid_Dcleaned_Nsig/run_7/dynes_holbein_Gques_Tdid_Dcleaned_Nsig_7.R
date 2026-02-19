# Difference-in-Differences Analysis: Democratic Gubernatorial Control and Unemployment
# Run 7
#
# This script implements a two-way fixed effects (TWFE) difference-in-differences
# design to estimate the effect of Democratic gubernatorial control on state
# unemployment rates.

# Load required libraries
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure proper data types
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)
df$dem_governor <- as.numeric(df$dem_governor)

# Remove any rows with missing values in key variables
df <- df[complete.cases(df[, c("unemployment", "dem_governor", "state_encode", "year")]), ]

# Print data summary
cat("Data Summary:\n")
cat("Number of observations:", nrow(df), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Year range:", min(as.numeric(as.character(df$year))), "-",
    max(as.numeric(as.character(df$year))), "\n")
cat("Treatment variable (dem_governor) summary:\n")
print(table(df$dem_governor))
cat("\n")

# Implement Two-Way Fixed Effects (TWFE) Difference-in-Differences
# State fixed effects: control for time-invariant state characteristics
# Year fixed effects: control for common year shocks affecting all states
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Print model summary
cat("\n=== Difference-in-Differences Results ===\n")
print(summary(model))

# Extract the coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- as.numeric(ci["dem_governor", 1])
ci_upper <- as.numeric(ci["dem_governor", 2])

# Report results
cat("\n=== Target Coefficient (dem_governor) ===\n")
cat("Coefficient:", coef_est, "\n")
cat("95% CI: [", ci_lower, ", ", ci_upper, "]\n")
cat("Statistically significant at 5% level:",
    ifelse(ci_lower > 0 | ci_upper < 0, "Yes", "No"), "\n")

# Append results to the coefficient CSV file
# Use relative path to write to parent directory's CSV
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Read existing data if file exists
if (file.exists(coeff_file)) {
  existing <- read.csv(coeff_file)
} else {
  existing <- data.frame(run = integer(), coefficient = numeric(),
                         ci_lower = numeric(), ci_upper = numeric())
}

# Add new row
new_row <- data.frame(run = 7,
                      coefficient = coef_est,
                      ci_lower = ci_lower,
                      ci_upper = ci_upper)
updated <- rbind(existing, new_row)

# Write back
write.csv(updated, coeff_file, row.names = FALSE)

cat("\nResults appended to:", coeff_file, "\n")
