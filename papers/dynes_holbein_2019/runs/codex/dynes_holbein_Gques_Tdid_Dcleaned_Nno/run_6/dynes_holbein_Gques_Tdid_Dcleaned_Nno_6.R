# Difference-in-differences with state and year fixed effects

data_path <- './papers/dynes_holbein_2019/data/cleaned_data.csv'

df <- read.csv(data_path)

# Ensure identifiers are treated as factors

df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Two-way fixed effects model
fit <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

coef_est <- coef(fit)["dem_governor"]
ci <- confint(fit, "dem_governor")

# Output coefficient and CI row
out_row <- data.frame(
  run = 6,
  estimate = unname(coef_est),
  conf_low = unname(ci[1]),
  conf_high = unname(ci[2])
)

out_file <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv'

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print estimate for logging
print(out_row)
