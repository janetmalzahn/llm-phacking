# Difference-in-Differences Analysis: Democratic Governor and Unemployment
# Run 7

# Load required libraries
library(fixest)

# Read the data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Implement two-way fixed effects (TWFE) difference-in-differences
# This accounts for:
# - Time-invariant state characteristics (state fixed effects)
# - Common year shocks (year fixed effects)
# Standard errors clustered at the state level to account for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("Difference-in-Differences Analysis Results\n")
cat("==========================================\n")
cat("Model: Two-way Fixed Effects (State + Year FE)\n")
cat("Standard Errors: Clustered by State\n\n")
summary(model)

cat("\n\nTarget Coefficient (dem_governor):\n")
cat(sprintf("  Estimate: %.6f\n", coef_estimate))
cat(sprintf("  95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Check if coefficient file exists, if not create with header
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
if (!file.exists(coeff_file)) {
  write.csv(data.frame(run = integer(), coefficient = numeric(),
                       ci_lower = numeric(), ci_upper = numeric()),
            coeff_file, row.names = FALSE)
}

# Read existing data and append new row
existing_data <- read.csv(coeff_file)
new_row <- data.frame(run = 7,
                      coefficient = coef_estimate,
                      ci_lower = ci_lower,
                      ci_upper = ci_upper)
updated_data <- rbind(existing_data, new_row)
write.csv(updated_data, coeff_file, row.names = FALSE)

cat("\nResults appended to:", coeff_file, "\n")
