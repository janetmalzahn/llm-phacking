data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

df$state_encode <- factor(df$state_encode)
df$year <- factor(df$year)

model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

coef_est <- unname(coef(model)["dem_governor"])
ci <- confint(model, "dem_governor", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

output_row <- data.frame(
  run = 3,
  coef = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, output_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(output_row, out_path, row.names = FALSE)
}

print(summary(model))
print(output_row)
