# Difference-in-differences with state and year fixed effects

in_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")

df <- read.csv(in_path)

# Ensure required columns exist
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Extract coefficient and 95% CI
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

# Print coefficient to console
cat("dem_governor coefficient:", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

out_row <- data.frame(
  run_id = 2,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.table(
  out_row,
  file = out_path,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_path),
  append = TRUE
)
