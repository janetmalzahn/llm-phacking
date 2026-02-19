# Difference-in-differences with state and year fixed effects

# Load data
data_path <- './papers/dynes_holbein_2019/data/cleaned_data.csv'
df <- read.csv(data_path)

# Ensure correct types
# (state_encode/year are identifiers; treat as factors in FE)

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust SE by state
if (!requireNamespace('sandwich', quietly = TRUE) || !requireNamespace('lmtest', quietly = TRUE)) {
  stop('Required packages sandwich and lmtest are not available')
}

vcov_state <- sandwich::vcovCL(model, cluster = ~ state_encode, type = 'HC1')
coefs <- lmtest::coeftest(model, vcov. = vcov_state)

beta <- as.numeric(coefs['dem_governor', 'Estimate'])
se <- as.numeric(coefs['dem_governor', 'Std. Error'])

# 95% confidence interval
ci_lower <- beta - 1.96 * se
ci_upper <- beta + 1.96 * se

# Report target coefficient
cat('DID estimate for dem_governor:', beta, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results to CSV
out_path <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv'
row <- data.frame(run = 3, estimate = beta, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = TRUE, append = FALSE)
}
