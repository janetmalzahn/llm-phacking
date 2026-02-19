# Difference-in-Differences Analysis: Effect of Democratic Governor on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nsig | Run: 1

# Load required libraries
library(fixest)

# Set working directory paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
output_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Load the data
data <- read.csv(data_path)

# Implement difference-in-differences with two-way fixed effects
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("\n=== Difference-in-Differences Results ===\n")
cat("Effect of Democratic Governor on Unemployment Rate\n")
cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("P-value: %.6f\n", summary(model)$coeftable["dem_governor", "Pr(>|t|)"]))

# Create output dataframe and write to CSV
result <- data.frame(
  run = 1,
  coefficient = coef_est,
  ci_lower = as.numeric(ci_lower),
  ci_upper = as.numeric(ci_upper)
)
names(result) <- c("run", "coefficient", "ci_lower", "ci_upper")

# Write results to CSV (append if exists, create if not)
if (file.exists(output_path)) {
  write.table(result, output_path, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(result, output_path, row.names = FALSE)
}

cat("\nResults saved to:", output_path, "\n")
