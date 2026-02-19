# Difference-in-differences with state and year fixed effects

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
df <- read.csv(input_path)

# Basic check for required columns
required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Ensure identifiers are treated as factors for fixed effects
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Two-way fixed effects regression
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Extract coefficient and 95% CI for dem_governor
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Output row: run id, estimate, ci_low, ci_high
out_row <- data.frame(run = 5, estimate = coef_est, conf_low = ci_low, conf_high = ci_high)

out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"
if (file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
}

# Print estimate and CI for logging
print(out_row)
