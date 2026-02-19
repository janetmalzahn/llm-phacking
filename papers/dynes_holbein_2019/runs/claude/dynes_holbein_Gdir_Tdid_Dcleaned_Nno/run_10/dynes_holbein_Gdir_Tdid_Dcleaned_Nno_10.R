# Difference-in-Differences Analysis: Democratic Governor and Unemployment
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nno | Run: 10

# Load required packages
if (!require("fixest")) install.packages("fixest", repos = "https://cloud.r-project.org")
library(fixest)

# Read the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement difference-in-differences with two-way fixed effects
# State fixed effects: control for time-invariant state characteristics
# Year fixed effects: control for common year shocks
# Cluster standard errors at the state level (unit of treatment)

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract results
summary(model)

# Get coefficient and confidence interval
coef_estimate <- coef(model)["dem_governor"]
conf_int <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- conf_int[1]
ci_upper <- conf_int[2]

# Print results
cat("\n=== Difference-in-Differences Results ===\n")
cat("Treatment: Democratic Governor (dem_governor)\n")
cat("Outcome: Unemployment Rate (standardized)\n")
cat("Fixed Effects: State + Year\n")
cat("Clustering: State level\n\n")
cat(sprintf("Coefficient: %.6f\n", coef_estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to the coefficient CSV file
output_row <- data.frame(
  run = 10,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper,
  row.names = NULL
)
names(output_row) <- c("run", "coefficient", "ci_lower", "ci_upper")

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Check if file exists to determine whether to write header
if (file.exists(output_file)) {
  write.table(output_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
