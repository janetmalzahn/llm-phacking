# Difference-in-differences with state and year fixed effects
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nsig | Run: 3

options(stringsAsFactors = FALSE)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure identifiers are treated as factors for FE in lm fallback
if (!is.factor(df$state_encode)) df$state_encode <- as.factor(df$state_encode)
if (!is.factor(df$year)) df$year <- as.factor(df$year)

coef_est <- NA
ci_low <- NA
ci_high <- NA
model_used <- NA

# Prefer fixest for two-way FE with clustered SEs
if (requireNamespace("fixest", quietly = TRUE)) {
  library(fixest)
  model <- feols(unemployment ~ dem_governor | state_encode + year, data = df, cluster = "state_encode")
  coef_est <- as.numeric(coef(model)["dem_governor"])
  ci <- confint(model, parm = "dem_governor", level = 0.95)
  ci_low <- as.numeric(ci[1])
  ci_high <- as.numeric(ci[2])
  model_used <- "fixest"
} else {
  # Fallback to lm with two-way fixed effects
  model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)
  coef_est <- as.numeric(coef(model)["dem_governor"])
  ci <- confint(model, parm = "dem_governor", level = 0.95)
  ci_low <- as.numeric(ci[1])
  ci_high <- as.numeric(ci[2])
  model_used <- "lm"
}

# Report coefficient and CI to console
cat("Model used:", model_used, "\n")
cat("Estimated coefficient (dem_governor):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 3, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
