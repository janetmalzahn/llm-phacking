# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 3

# Load required packages
library(fixest)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Display data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Treatment (dem_governor) distribution:\n")
print(table(df$dem_governor))

# Two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Standard errors clustered at the state level (the treatment unit)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
cat("\n=== Difference-in-Differences Results ===\n")
summary(model)

# Extract coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Target Coefficient ===\n")
cat("Coefficient (dem_governor):", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Append results to coefficient file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Create data frame with results
results_row <- data.frame(
  run = 3,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists and append or create
if (file.exists(output_file)) {
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(results_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = TRUE, append = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
