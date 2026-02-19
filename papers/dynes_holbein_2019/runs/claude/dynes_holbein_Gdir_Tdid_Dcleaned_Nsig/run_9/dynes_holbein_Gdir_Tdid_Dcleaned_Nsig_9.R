# Difference-in-Differences Analysis: Democratic Governor and Unemployment
# Run ID: 9

# Load required libraries
library(fixest)

# Read the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Display basic data info
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Years:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Treatment variable (dem_governor) distribution:\n")
print(table(df$dem_governor))

# Implement two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Standard errors clustered at state level to account for serial correlation

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n========================================\n")
cat("Difference-in-Differences Results\n")
cat("========================================\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n========================================\n")
cat("Target Coefficient Summary\n")
cat("========================================\n")
cat("Coefficient (dem_governor):", coef_estimate, "\n")
cat("95% CI Lower:", ci_lower, "\n")
cat("95% CI Upper:", ci_upper, "\n")

# Check significance
se <- sqrt(vcov(model)["dem_governor", "dem_governor"])
t_stat <- coef_estimate / se
p_value <- 2 * pt(-abs(t_stat), df = model$nobs - model$nparams)
cat("Standard Error:", se, "\n")
cat("t-statistic:", t_stat, "\n")

# Append results to CSV file
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Create results row
results_row <- data.frame(
  run = 9,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists and append or create
if (file.exists(output_file)) {
  # Read existing data and append
  existing_data <- read.csv(output_file)
  combined_data <- rbind(existing_data, results_row)
  write.csv(combined_data, output_file, row.names = FALSE)
} else {
  # Create new file
  write.csv(results_row, output_file, row.names = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
