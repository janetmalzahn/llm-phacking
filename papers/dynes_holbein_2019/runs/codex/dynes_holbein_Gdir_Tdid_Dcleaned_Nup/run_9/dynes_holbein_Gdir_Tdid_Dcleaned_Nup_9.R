# Difference-in-differences with state and year fixed effects
# Data source: CSPPD cleaned data

suppressPackageStartupMessages({
  library(fixest)
})

# Load data (relative path required)
data_path <- file.path('..', '..', '..', 'data', 'cleaned_data.csv')
df <- read.csv(data_path)

# Estimate DiD with state and year fixed effects, cluster SEs by state
model <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df,
               cluster = ~state_encode)

# Extract coefficient and 95% CI
est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)

# Prepare output row
out <- data.frame(
  run = 9,
  estimate = as.numeric(est),
  ci_low = as.numeric(ci[1]),
  ci_high = as.numeric(ci[2])
)

# Append to CSV (create if needed)
coeff_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
if (file.exists(coeff_path)) {
  existing <- read.csv(coeff_path)
  combined <- rbind(existing, out)
  write.csv(combined, coeff_path, row.names = FALSE)
} else {
  write.csv(out, coeff_path, row.names = FALSE)
}

# Print key results
print(out)
