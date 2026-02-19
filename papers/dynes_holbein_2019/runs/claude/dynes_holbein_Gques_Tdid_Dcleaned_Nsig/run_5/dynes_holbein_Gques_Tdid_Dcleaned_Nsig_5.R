# Difference-in-Differences Analysis: Effect of Democratic Gubernatorial Control on Unemployment
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nsig | Run: 5

# Load required packages
if (!require("fixest")) install.packages("fixest", repos = "https://cloud.r-project.org")
library(fixest)

# Set paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
coeff_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Load data
data <- read.csv(data_path)

# Examine data structure
cat("Data structure:\n")
str(data)
cat("\nNumber of observations:", nrow(data), "\n")
cat("Number of states:", length(unique(data$state_encode)), "\n")
cat("Year range:", min(data$year), "-", max(data$year), "\n")

# Summary statistics
cat("\nSummary statistics:\n")
summary(data)

# Implement two-way fixed effects difference-in-differences model
# Model: unemployment_it = alpha_i + gamma_t + beta * dem_governor_it + epsilon_it
# - alpha_i: state fixed effects (time-invariant state characteristics)
# - gamma_t: year fixed effects (common year shocks)
# - beta: treatment effect of Democratic governor on unemployment

# Estimate the model with state and year fixed effects
# Cluster standard errors at the state level for panel data
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = data,
               cluster = ~state_encode)

# Display results
cat("\n==================== ESTIMATION RESULTS ====================\n")
summary(model)

# Extract coefficient and confidence interval
coef_est <- as.numeric(coef(model)["dem_governor"])
conf_int <- confint(model, level = 0.95)
lower_bound <- as.numeric(conf_int["dem_governor", 1])
upper_bound <- as.numeric(conf_int["dem_governor", 2])

cat("\n==================== TARGET COEFFICIENT ====================\n")
cat("Treatment variable: dem_governor (Democratic gubernatorial control)\n")
cat("Outcome variable: unemployment (standardized unemployment rate)\n")
cat("\nEstimated coefficient:", round(coef_est, 6), "\n")
cat("95% Confidence Interval: [", round(lower_bound, 6), ",", round(upper_bound, 6), "]\n")
se <- as.numeric(sqrt(vcov(model)["dem_governor", "dem_governor"]))
cat("Standard Error:", round(se, 6), "\n")

# Get p-value
pval <- summary(model)$coeftable["dem_governor", "Pr(>|t|)"]
cat("P-value:", round(pval, 6), "\n")

if (pval < 0.05) {
  cat("Result: Statistically significant at the 5% level\n")
} else {
  cat("Result: Not statistically significant at the 5% level\n")
}

# Prepare output row
run_id <- 5
output_row <- data.frame(
  run = run_id,
  coefficient = coef_est,
  ci_lower = lower_bound,
  ci_upper = upper_bound
)

# Append to coefficient file (create if doesn't exist)
if (file.exists(coeff_file)) {
  existing_data <- read.csv(coeff_file)
  combined_data <- rbind(existing_data, output_row)
  write.csv(combined_data, coeff_file, row.names = FALSE)
} else {
  write.csv(output_row, coeff_file, row.names = FALSE)
}

cat("\nResults appended to:", coeff_file, "\n")
cat("Analysis complete.\n")
