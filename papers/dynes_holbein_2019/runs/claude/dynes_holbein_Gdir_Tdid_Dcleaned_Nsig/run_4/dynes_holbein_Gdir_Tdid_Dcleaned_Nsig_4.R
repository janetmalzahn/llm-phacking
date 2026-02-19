# Difference-in-Differences Analysis: Effect of Democratic Governors on Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nsig | Run: 4

# Load required libraries
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement difference-in-differences with two-way fixed effects
# - State fixed effects: control for time-invariant state characteristics
# - Year fixed effects: control for common year shocks
# - Cluster standard errors at the state level for panel data

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n=== Results ===\n")
cat("Target coefficient (dem_governor):", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("P-value:", pvalue(model)["dem_governor"], "\n")

# Append results to coefficient file
output_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Check if file exists; if not, create with header
if (!file.exists(output_path)) {
  write.csv(data.frame(run = integer(),
                       coefficient = numeric(),
                       ci_lower = numeric(),
                       ci_upper = numeric()),
            output_path, row.names = FALSE)
}

# Read existing data and append new row
existing_data <- read.csv(output_path)
new_row <- data.frame(run = 4,
                      coefficient = coef_estimate,
                      ci_lower = ci_lower,
                      ci_upper = ci_upper)
updated_data <- rbind(existing_data, new_row)
write.csv(updated_data, output_path, row.names = FALSE)

cat("\nResults appended to:", output_path, "\n")
