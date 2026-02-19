# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Using state and year fixed effects with clustered standard errors

# Load required libraries
library(fixest)

# Set working directory paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
data <- read.csv(data_path)

# Ensure proper factor encoding for fixed effects
data$state_encode <- as.factor(data$state_encode)
data$year <- as.factor(data$year)

# Estimate difference-in-differences model with two-way fixed effects
# State fixed effects: control for time-invariant state characteristics
# Year fixed effects: control for common year shocks
# Cluster standard errors at state level to account for serial correlation
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Display results
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- as.numeric(ci[1])
ci_upper <- as.numeric(ci[2])

# Print results
cat("\n=== Results ===\n")
cat("Coefficient (dem_governor):", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ", ", ci_upper, "]\n")

# Create results data frame
results <- data.frame(
  run = 10,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Write to CSV file (append if exists, create with header if not)
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

if (file.exists(output_file)) {
  write.table(results, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(results, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
