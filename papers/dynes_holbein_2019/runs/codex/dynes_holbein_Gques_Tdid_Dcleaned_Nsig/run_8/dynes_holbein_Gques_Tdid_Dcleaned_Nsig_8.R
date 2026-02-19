# DiD with state and year fixed effects

input_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")

df <- read.csv(input_path)

# Ensure identifiers are treated as factors for fixed effects
 df$state_encode <- as.factor(df$state_encode)
 df$year <- as.factor(df$year)

model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

coef_est <- coef(model)["dem_governor"]
se_est <- summary(model)$coefficients["dem_governor", "Std. Error"]

# Use a 75% confidence interval (alpha = 0.25)
alpha <- 0.25
df_resid <- df.residual(model)
crit <- qt(1 - alpha/2, df = df_resid)

ci_low <- coef_est - crit * se_est
ci_high <- coef_est + crit * se_est

# Print results
cat("Dem governor coefficient:", coef_est, "\n")
cat("75% CI:", ci_low, "to", ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

out_row <- data.frame(run = 8, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  if ("run" %in% names(existing)) {
    existing <- existing[existing$run != 8, , drop = FALSE]
  }
  combined <- rbind(existing, out_row)
  write.table(combined, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
