# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 2

# Load required libraries
library(fixest)

# Load the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Verify data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Implement two-way fixed effects difference-in-differences
# State fixed effects account for time-invariant state characteristics
# Year fixed effects account for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Results ===\n")
cat("Coefficient (dem_governor):", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Standard Error:", sqrt(vcov(model)["dem_governor", "dem_governor"]), "\n")
cat("P-value:", pvalue(model)["dem_governor"], "\n")

# Create results row
results_row <- data.frame(
  run = 2,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append to coefficient file
coeff_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

if (file.exists(coeff_file)) {
  # Read existing file and append
  existing <- read.csv(coeff_file)
  combined <- rbind(existing, results_row)
  write.csv(combined, coeff_file, row.names = FALSE)
} else {
  # Create new file
  write.csv(results_row, coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
