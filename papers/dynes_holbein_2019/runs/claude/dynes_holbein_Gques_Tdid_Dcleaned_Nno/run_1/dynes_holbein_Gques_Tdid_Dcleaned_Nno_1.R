# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Panel data with state and year fixed effects

# Load required libraries
library(fixest)

# Read the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check the data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Convert identifiers to factors for fixed effects
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Estimate two-way fixed effects difference-in-differences model
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display results
summary(model)

# Extract the coefficient and confidence interval
coef_estimate <- as.numeric(coef(model)["dem_governor"])
ci <- confint(model, level = 0.95)
ci_lower <- as.numeric(ci["dem_governor", 1])
ci_upper <- as.numeric(ci["dem_governor", 2])

cat("\n=== Results ===\n")
cat("Effect of Democratic Governor on Unemployment Rate:\n")
cat("Coefficient:", round(coef_estimate, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Append results to the coefficient CSV file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Create results row
results_row <- data.frame(
  run = 1,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists and append or create
if (file.exists(output_file)) {
  write.table(results_row, output_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.table(results_row, output_file, sep = ",", row.names = FALSE,
              col.names = TRUE, append = FALSE)
}

cat("\nResults appended to:", output_file, "\n")
