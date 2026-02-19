# Difference-in-differences with state and year fixed effects

data_path <- "../../../data/cleaned_data.csv"

df <- read.csv(data_path)

df$state_encode <- factor(df$state_encode)
df$year <- factor(df$year)

model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

coef_est <- unname(coef(model)["dem_governor"])
ci <- confint(model, "dem_governor", level = 0.95)
ci_lower <- unname(ci[1])
ci_upper <- unname(ci[2])

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"
row <- data.frame(run = 4, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(row, out_path, row.names = FALSE)
}

print(coef_est)
print(c(ci_lower = ci_lower, ci_upper = ci_upper))
