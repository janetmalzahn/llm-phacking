# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Two-way fixed effects (TWFE) model with state and year fixed effects

# Load required libraries
library(fixest)

# Load the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Convert identifiers to factors for fixed effects
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Estimate two-way fixed effects model
# This is the standard difference-in-differences estimator for panel data
# - State fixed effects control for time-invariant state characteristics
# - Year fixed effects control for common year shocks
# - Clustering standard errors at the state level for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
summary(model)

# Extract coefficient and 95% confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n--- Results ---\n")
cat("Coefficient (dem_governor):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV file
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

# Create data frame with results
results <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists to determine whether to add header
if (file.exists(output_file)) {
  write.table(results, file = output_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.table(results, file = output_file, append = FALSE, sep = ",",
              row.names = FALSE, col.names = TRUE)
}

cat("\nResults appended to:", output_file, "\n")
