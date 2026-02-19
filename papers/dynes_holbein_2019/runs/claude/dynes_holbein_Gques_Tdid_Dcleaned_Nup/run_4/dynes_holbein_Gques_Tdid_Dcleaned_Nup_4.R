# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 4

# Load required packages
library(fixest)

# Read the data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Two-way fixed effects difference-in-differences model
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
# Standard errors clustered at the state level to account for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Print model summary
summary(model)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("\n=== Results ===\n")
cat("Coefficient (dem_governor):", round(coef_est, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Append results to coefficient file
results <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists to determine whether to write header
if (file.exists(output_file)) {
  write.table(results, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(results, file = output_file, sep = ",",
              row.names = FALSE, col.names = TRUE, append = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
