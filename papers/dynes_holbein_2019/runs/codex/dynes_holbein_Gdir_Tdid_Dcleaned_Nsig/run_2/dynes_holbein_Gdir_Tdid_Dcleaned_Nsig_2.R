# Difference-in-differences with state and year fixed effects
# NOTE: This script follows the requested specification and reports standard (model-based) confidence intervals.

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(input_path)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Two-way fixed effects DID
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Extract coefficient and 95% CI for dem_governor
coef_name <- "dem_governor"
coef_est <- unname(coef(model)[coef_name])
ci <- confint(model, parm = coef_name, level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report to console
cat("Estimated effect of dem_governor:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
new_row <- data.frame(run = 2, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
