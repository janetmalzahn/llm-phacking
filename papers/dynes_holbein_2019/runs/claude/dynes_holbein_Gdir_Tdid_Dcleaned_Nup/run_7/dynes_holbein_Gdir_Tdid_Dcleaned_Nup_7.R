# Difference-in-differences analysis: Democratic governorship and unemployment
# Run 7

# Load required packages
library(fixest)

# Read data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Implement two-way fixed effects difference-in-differences
# State fixed effects control for time-invariant state characteristics
# Year fixed effects control for common year shocks
# Cluster standard errors at state level (unit of treatment)
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and confidence interval
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, level = 0.95)["dem_governor", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print results
cat("Difference-in-Differences Results\n")
cat("==================================\n")
cat("Treatment: Democratic Governor (vs. Republican)\n")
cat("Outcome: Standardized Unemployment Rate\n")
cat("Model: Two-way fixed effects (state + year FE)\n")
cat("Standard errors: Clustered at state level\n\n")
summary(model)
cat("\n")
cat(sprintf("Coefficient estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient file
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

# Check if file exists; if not, create with header
if (!file.exists(output_file)) {
  write.csv(data.frame(run = integer(), coefficient = numeric(),
                       ci_lower = numeric(), ci_upper = numeric()),
            output_file, row.names = FALSE)
}

# Read existing data and append new row
existing <- read.csv(output_file)
new_row <- data.frame(run = 7, coefficient = as.numeric(coef_est),
                      ci_lower = as.numeric(ci_lower), ci_upper = as.numeric(ci_upper))
updated <- rbind(existing, new_row)
write.csv(updated, output_file, row.names = FALSE)

cat(sprintf("\nResults appended to %s\n", output_file))
