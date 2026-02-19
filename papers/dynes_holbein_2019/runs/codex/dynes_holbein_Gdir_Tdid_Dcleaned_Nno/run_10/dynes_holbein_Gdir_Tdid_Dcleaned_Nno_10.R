# Difference-in-differences with state and year fixed effects

input_path <- "../../../data/cleaned_data.csv"

df <- read.csv(input_path)

# Ensure expected columns exist
required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop rows with missing key variables
analysis_df <- df[complete.cases(df[, required_cols]), required_cols]

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = analysis_df)

coef_est <- coef(model)["dem_governor"]
ci <- suppressMessages(confint(model, "dem_governor", level = 0.95))
ci_low <- ci[1]
ci_high <- ci[2]

# Output coefficient to console
cat("dem_governor coefficient:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

if (file.exists(out_path)) {
  out_df <- read.csv(out_path)
} else {
  out_df <- data.frame(run = integer(), estimate = numeric(), conf_low = numeric(), conf_high = numeric())
}

new_row <- data.frame(run = 10, estimate = coef_est, conf_low = ci_low, conf_high = ci_high)

out_df <- rbind(out_df, new_row)

write.csv(out_df, out_path, row.names = FALSE)
