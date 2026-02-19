# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nsig | Run: 6
# Difference-in-differences with state and year fixed effects

options(stringsAsFactors = FALSE)

data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

d <- read.csv(data_path)

required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Fit two-way fixed effects model
coef_name <- "dem_governor"

if (requireNamespace("fixest", quietly = TRUE)) {
  library(fixest)
  m <- feols(unemployment ~ dem_governor | state_encode + year, data = d, cluster = "state_encode")
  b <- coef(m)[coef_name]
  ci <- confint(m, coef_name, level = 0.95)
  ci_low <- as.numeric(ci[1])
  ci_high <- as.numeric(ci[2])
  se_used <- NA
  se_type <- "cluster_state"
} else if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  m <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)
  vc <- sandwich::vcovCL(m, cluster = d$state_encode)
  se <- sqrt(diag(vc))[coef_name]
  b <- coef(m)[coef_name]
  ci_low <- b - 1.96 * se
  ci_high <- b + 1.96 * se
  se_used <- se
  se_type <- "cluster_state"
} else {
  m <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)
  se <- summary(m)$coef[coef_name, "Std. Error"]
  b <- coef(m)[coef_name]
  ci_low <- b - 1.96 * se
  ci_high <- b + 1.96 * se
  se_used <- se
  se_type <- "ols"
}

cat("Coefficient (dem_governor):", b, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("SE type:", se_type, "\n")

# Append results
out <- data.frame(run = 6, coef = b, ci_low = ci_low, ci_high = ci_high)

csv_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"
if (!file.exists(csv_path)) {
  write.csv(out, csv_path, row.names = FALSE)
} else {
  write.table(out, csv_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
