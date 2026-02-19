# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 3

# Load required libraries
library(fixest)

# Set working directory paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load the data
df <- read.csv(data_path)

# Check data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Variables:", names(df), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Missing values:\n")
print(colSums(is.na(df)))

# Remove rows with missing values in key variables
df_complete <- df[complete.cases(df[, c("unemployment", "dem_governor", "state_encode", "year")]), ]
cat("\nComplete cases:", nrow(df_complete), "\n")

# Implement two-way fixed effects DiD model
# This accounts for:
# - State fixed effects: time-invariant state characteristics
# - Year fixed effects: common year shocks
# - Clustered standard errors at state level for proper inference

model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df_complete,
               cluster = ~state_encode)

# Display results
cat("\n=== Difference-in-Differences Results ===\n")
summary(model)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)
ci_lower <- ci["dem_governor", "2.5 %"]
ci_upper <- ci["dem_governor", "97.5 %"]

cat("\n=== Target Coefficient ===\n")
cat("Coefficient (dem_governor):", round(coef_est, 6), "\n")
cat("95% CI: [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n")

# Prepare results for output
run_id <- 3
results <- data.frame(
  run = run_id,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Output file path (write to current working directory)
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

# Append to coefficient file (create with header if doesn't exist)
if (file.exists(coeff_file)) {
  write.table(results, coeff_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(results, coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
