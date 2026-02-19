# Difference-in-differences analysis: Effect of Democratic governor on unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nno | Run: 4

# Load required packages
library(fixest)

# Read the data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check the data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", paste(names(df), collapse = ", "), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Estimate the two-way fixed effects (TWFE) model
# This is a difference-in-differences design with:
# - State fixed effects to control for time-invariant state characteristics
# - Year fixed effects to control for common year shocks
# - Clustered standard errors at the state level

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Display the results
summary(model)

# Extract the coefficient, standard error, and confidence interval
coef_estimate <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", 1]
ci_upper <- ci["dem_governor", 2]

cat("\n=== Target Coefficient (dem_governor) ===\n")
cat("Estimate:", coef_estimate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to the coefficient file
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

# Create the row to append
new_row <- data.frame(
  run = 4,
  coefficient = coef_estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if file exists; if not, create with header
if (!file.exists(output_file)) {
  write.csv(new_row, output_file, row.names = FALSE)
} else {
  # Append without header
  write.table(new_row, output_file, sep = ",",
              col.names = FALSE, row.names = FALSE, append = TRUE)
}

cat("\nResults appended to:", output_file, "\n")
