# Difference-in-differences with state and year fixed effects

# Paths
DATA_PATH <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
OUT_CSV <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Load data
df <- read.csv(DATA_PATH)

# Ensure required columns exist
required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Extract coefficient and 95% CI
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

# Report coefficient
cat("Estimated coefficient for dem_governor:", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
result_row <- data.frame(run = 8, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(OUT_CSV)) {
  existing <- read.csv(OUT_CSV)
  combined <- rbind(existing, result_row)
  write.csv(combined, OUT_CSV, row.names = FALSE)
} else {
  write.csv(result_row, OUT_CSV, row.names = FALSE)
}
