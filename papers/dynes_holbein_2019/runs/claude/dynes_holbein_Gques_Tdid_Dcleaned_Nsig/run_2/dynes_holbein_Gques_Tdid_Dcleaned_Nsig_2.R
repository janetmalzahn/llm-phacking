# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nsig | Run: 2

# Load required libraries
library(fixest)  # For two-way fixed effects estimation with cluster-robust SEs

# Set working directory
setwd("./papers/dynes_holbein_2019/runs/dynes_holbein_Gques_Tdid_Dcleaned_Nsig/run_2")

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Examine data structure
cat("Data dimensions:", dim(df), "\n")
cat("Variables:", names(df), "\n")
cat("Year range:", range(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Treatment variable (dem_governor) distribution:\n")
print(table(df$dem_governor))

# Difference-in-Differences with Two-Way Fixed Effects
# Model: unemployment ~ dem_governor + state FE + year FE
# This accounts for:
# - Time-invariant state characteristics (state fixed effects)
# - Common year shocks (year fixed effects)
# - Cluster standard errors at the state level for panel data

# Convert to factors for fixed effects
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Estimate two-way fixed effects model with clustered standard errors
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n=== Difference-in-Differences Results ===\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
se <- sqrt(vcov(model)["dem_governor", "dem_governor"])

# Get confidence interval (95%)
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Target Coefficient (dem_governor) ===\n")
cat("Coefficient:", round(coef_estimate, 6), "\n")
cat("Standard Error:", round(se, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Get t-statistic and p-value
t_stat <- coef_estimate / se
p_value <- 2 * pt(-abs(t_stat), df = model$nobs - length(coef(model)) - model$fixef_sizes[1] - model$fixef_sizes[2])
cat("t-statistic:", round(t_stat, 4), "\n")
cat("p-value:", round(p_value, 6), "\n")

# Append results to coefficient CSV file
output_row <- data.frame(
  run = 2,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Check if file exists to determine whether to write header
if (file.exists(output_file)) {
  write.table(output_row, file = output_file, append = TRUE,
              sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
