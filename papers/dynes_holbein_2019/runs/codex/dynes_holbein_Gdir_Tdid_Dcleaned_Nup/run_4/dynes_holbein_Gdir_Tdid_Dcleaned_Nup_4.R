# DiD with state and year fixed effects

options(stringsAsFactors = FALSE)

data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(data_path)

needed <- c("dem_governor", "unemployment", "state_encode", "year")
missing_vars <- setdiff(needed, names(df))
if (length(missing_vars) > 0) {
  stop(paste("Missing variables:", paste(missing_vars, collapse = ", ")))
}

df <- df[needed]

# Drop missing values on required variables
complete_idx <- complete.cases(df)
if (!all(complete_idx)) {
  df <- df[complete_idx, ]
}

# Ensure identifiers are treated as factors for FE in fallback models
# (fixest can handle numeric ids, but this keeps things consistent)
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

if (requireNamespace("fixest", quietly = TRUE)) {
  model <- fixest::feols(unemployment ~ dem_governor | state_encode + year, data = df, cluster = ~state_encode)
  coef_est <- as.numeric(stats::coef(model)["dem_governor"])
  ci <- stats::confint(model, "dem_governor")
  ci_low <- as.numeric(ci[1])
  ci_high <- as.numeric(ci[2])
} else {
  # Fallback to lm with cluster-robust SEs
  model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

  if (requireNamespace("sandwich", quietly = TRUE)) {
    vcov_cl <- sandwich::vcovCL(model, cluster = df$state_encode, type = "HC1")
    se <- sqrt(diag(vcov_cl))["dem_governor"]
  } else {
    se <- summary(model)$coefficients["dem_governor", "Std. Error"]
  }

  coef_est <- as.numeric(coef(model)["dem_governor"])
  ci_low <- coef_est - 1.96 * se
  ci_high <- coef_est + 1.96 * se
}

# Write/append results
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

new_row <- data.frame(
  run = 4,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}

# Print key estimate
cat("dem_governor estimate:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
