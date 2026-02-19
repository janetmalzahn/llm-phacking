# Difference-in-differences with state and year fixed effects

# Load data
input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(input_path)

# Basic validation
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Fit DiD model with state and year fixed effects
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Extract coefficient and standard error
coef_est <- coef(model)["dem_governor"]
se_est <- summary(model)$coefficients["dem_governor", "Std. Error"]

# 95% confidence interval using normal approximation
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_lower <- coef_est - z * se_est
ci_upper <- coef_est + z * se_est

# Print results
cat("Estimated coefficient (dem_governor):", coef_est, "\n")
cat("95% CI:", ci_lower, "to", ci_upper, "\n")

# Append results to CSV
output_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

if (!file.exists(output_path)) {
  write.table(
    data.frame(run = integer(0), estimate = numeric(0), ci_lower = numeric(0), ci_upper = numeric(0)),
    file = output_path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

write.table(
  data.frame(run = 7, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
  file = output_path,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
