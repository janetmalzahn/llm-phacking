# Difference-in-differences with state and year fixed effects
# Data source: CSPPD (cleaned_data.csv)

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
output_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Load data
panel <- read.csv(input_path)

# Keep required columns and drop missing values
panel <- panel[, c("state_encode", "year", "dem_governor", "unemployment")]
panel <- panel[complete.cases(panel), ]

# Fixed effects via factor dummies
panel$state_fe <- factor(panel$state_encode)
panel$year_fe <- factor(panel$year)

model <- lm(unemployment ~ dem_governor + state_fe + year_fe, data = panel)

# Extract coefficient and confidence interval for dem_governor
coef_est <- coef(model)["dem_governor"]
ci <- suppressMessages(confint(model, "dem_governor"))

# Prepare output row
out_row <- data.frame(
  run = 9,
  coef = as.numeric(coef_est),
  ci_lower = as.numeric(ci[1]),
  ci_upper = as.numeric(ci[2])
)

# Append to CSV (create with header if missing)
if (file.exists(output_csv)) {
  write.table(out_row, output_csv, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, output_csv, sep = ",", row.names = FALSE,
              col.names = TRUE, append = FALSE)
}

# Print model summary and coefficient
print(summary(model))
print(out_row)
