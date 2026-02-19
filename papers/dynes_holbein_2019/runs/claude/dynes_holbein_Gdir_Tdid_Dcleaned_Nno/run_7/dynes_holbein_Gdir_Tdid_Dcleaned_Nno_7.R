# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run 7

# Load required libraries
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects difference-in-differences model
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year, data = df)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

# Print results
cat("Difference-in-Differences Regression Results\n")
cat("==============================================\n")
cat(sprintf("Coefficient (dem_governor): %.10f\n", coef_estimate))
cat(sprintf("95%% CI: [%.10f, %.10f]\n", ci_lower, ci_upper))
summary(model)

# Append results to coefficient file
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(
  run = 7,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.table(new_row, file = coeff_file, sep = ",", row.names = FALSE,
            col.names = FALSE, append = TRUE)

cat("\nResults appended to coefficient file.\n")
