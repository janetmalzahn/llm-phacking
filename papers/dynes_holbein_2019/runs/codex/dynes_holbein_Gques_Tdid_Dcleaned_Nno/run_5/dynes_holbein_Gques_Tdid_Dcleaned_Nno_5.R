# Difference-in-differences with state and year fixed effects

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(input_path)

# Ensure expected columns exist
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Drop rows with missing values in key variables
df <- df[complete.cases(df[, required_cols]), ]

# Fit two-way fixed effects model
use_fixest <- requireNamespace("fixest", quietly = TRUE)

if (use_fixest) {
  # feols with state and year fixed effects; cluster by state
  model <- fixest::feols(unemployment ~ dem_governor | state_encode + year, data = df, cluster = ~state_encode)
  coef_est <- stats::coef(model)["dem_governor"]
  se_est <- sqrt(diag(stats::vcov(model)))["dem_governor"]
} else {
  # Fallback to lm with factor fixed effects
  model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

  if (requireNamespace("sandwich", quietly = TRUE)) {
    # Cluster-robust SE by state if sandwich is available
    vc <- sandwich::vcovCL(model, cluster = df$state_encode)
    se_est <- sqrt(diag(vc))["dem_governor"]
  } else {
    # Default to conventional SE
    se_est <- summary(model)$coef["dem_governor", "Std. Error"]
  }

  coef_est <- coef(model)["dem_governor"]
}

# 95% confidence interval
ci_low <- coef_est - 1.96 * se_est
ci_high <- coef_est + 1.96 * se_est

# Output CSV append
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

row <- data.frame(run = 5, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", col.names = TRUE, row.names = FALSE, append = FALSE)
}

# Print estimate for visibility if running interactively
print(row)
