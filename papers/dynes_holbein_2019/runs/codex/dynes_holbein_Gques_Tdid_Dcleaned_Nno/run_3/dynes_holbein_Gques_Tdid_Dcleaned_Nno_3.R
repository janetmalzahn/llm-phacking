# DiD for state-year panel: state and year fixed effects

input_path <- './papers/dynes_holbein_2019/data/cleaned_data.csv'

df <- read.csv(input_path)

# Ensure required columns exist
required_cols <- c('state_encode', 'year', 'dem_governor', 'unemployment')
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste('Missing columns:', paste(missing_cols, collapse = ', ')))
}

# Fixed effects DiD via OLS with state and year dummies
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

coef_est <- coef(model)['dem_governor']
se_est <- sqrt(vcov(model)['dem_governor', 'dem_governor'])

# 95% confidence interval
alpha <- 0.05
crit <- qt(1 - alpha/2, df = df.residual(model))
ci_lower <- coef_est - crit * se_est
ci_upper <- coef_est + crit * se_est

# Print target coefficient and CI to console
cat('dem_governor coefficient:', coef_est, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results to CSV
out_path <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv'

out_row <- data.frame(
  run = 3,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(out_path)) {
  write.table(out_row, out_path, sep = ',', row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(out_row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
}
