# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# State-year panel data with two-way fixed effects

# Load required packages
library(fixest)

# Read the data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Two-way fixed effects model: state and year fixed effects
# Clustered standard errors at the state level (the unit of treatment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- as.numeric(ci[1])
ci_upper <- as.numeric(ci[2])

# Print results
cat("=== Difference-in-Differences Results ===\n")
cat("Effect of Democratic Governor on Unemployment Rate (standardized)\n\n")
summary(model)
cat("\nCoefficient:", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ", ", ci_upper, "]\n")

# Create results dataframe
results <- data.frame(
  run = 2,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Write to CSV (append to existing file or create new)
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

if (file.exists(output_file)) {
  write.table(results, file = output_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(results, file = output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
