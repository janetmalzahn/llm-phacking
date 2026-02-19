# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run: 1
# Difference-in-differences with state and year fixed effects

options(stringsAsFactors = FALSE)

data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found: ", data_path)
}

df <- read.csv(data_path)

needed <- c("state_encode", "year", "dem_governor", "unemployment")
missing <- setdiff(needed, names(df))
if (length(missing) > 0) {
  stop("Missing required columns: ", paste(missing, collapse = ", "))
}

# Keep complete cases on required variables
cc <- complete.cases(df[, needed])
df <- df[cc, ]

# Ensure correct types
# Use factors for fixed effects in base lm fallback
df$state_encode_f <- as.factor(df$state_encode)
df$year_f <- as.factor(df$year)

coef_est <- NA_real_
se_est <- NA_real_
ci_lower <- NA_real_
ci_upper <- NA_real_

if (requireNamespace("fixest", quietly = TRUE)) {
  # Two-way fixed effects with clustered SE by state
  fit <- fixest::feols(unemployment ~ dem_governor | state_encode + year, data = df, cluster = ~state_encode)
  coef_est <- stats::coef(fit)["dem_governor"]
  se_est <- sqrt(diag(stats::vcov(fit)))["dem_governor"]
  ci_lower <- coef_est - 1.96 * se_est
  ci_upper <- coef_est + 1.96 * se_est
  method <- "fixest"
} else if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  fit <- lm(unemployment ~ dem_governor + state_encode_f + year_f, data = df)
  vc <- sandwich::vcovCL(fit, cluster = df$state_encode_f, type = "HC1")
  coef_est <- coef(fit)["dem_governor"]
  se_est <- sqrt(diag(vc))["dem_governor"]
  ci_lower <- coef_est - 1.96 * se_est
  ci_upper <- coef_est + 1.96 * se_est
  method <- "lm+vcovCL"
} else {
  # Fallback to conventional SE if clustering packages unavailable
  fit <- lm(unemployment ~ dem_governor + state_encode_f + year_f, data = df)
  sm <- summary(fit)
  coef_est <- sm$coefficients["dem_governor", "Estimate"]
  se_est <- sm$coefficients["dem_governor", "Std. Error"]
  ci_lower <- coef_est - 1.96 * se_est
  ci_upper <- coef_est + 1.96 * se_est
  method <- "lm"
}

# Report estimate
cat("Method:", method, "\n")
cat("Estimate (dem_governor):", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append output row
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

out_row <- data.frame(
  run = 1,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
