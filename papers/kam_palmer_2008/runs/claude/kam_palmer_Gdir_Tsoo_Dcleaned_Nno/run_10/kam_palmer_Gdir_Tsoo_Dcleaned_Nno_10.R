# kam_palmer_Gdir_Tsoo_Dcleaned_Nno_10.R
# Selection on observables: ATE of college on political participation
# Using OLS with full pre-treatment covariates and robust SEs

library(sandwich)
library(lmtest)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Dimensions:", nrow(df), "x", ncol(df), "\n")
cat("Treatment (college) distribution:\n")
print(table(df$college, useNA = "always"))
cat("Outcome (yppnscal) summary:\n")
print(summary(df$yppnscal))

# ---- Identify covariates ----
# All y1965_ and p1965_ variables (pre-treatment), excluding placebo variables
all_vars <- names(df)
covariate_names <- all_vars[grepl("^y1965_|^p1965_", all_vars)]
# Remove placebo variables
covariate_names <- covariate_names[!grepl("Placebo", covariate_names)]
cat("\nNumber of covariates:", length(covariate_names), "\n")

# ---- Handle missing data ----
# Check missingness
analysis_vars <- c("yppnscal", "college", covariate_names)
missing_per_var <- colSums(is.na(df[, analysis_vars]))
cat("\nVariables with missing values:\n")
print(missing_per_var[missing_per_var > 0])

# Complete case analysis on treatment and outcome
df_analysis <- df[complete.cases(df[, c("yppnscal", "college")]), ]
cat("\nObservations with non-missing treatment & outcome:", nrow(df_analysis), "\n")

# For covariates, impute missing values with column medians and add missingness indicators
for (v in covariate_names) {
  if (any(is.na(df_analysis[[v]]))) {
    miss_indicator <- paste0(v, "_miss")
    df_analysis[[miss_indicator]] <- as.integer(is.na(df_analysis[[v]]))
    df_analysis[[v]][is.na(df_analysis[[v]])] <- median(df_analysis[[v]], na.rm = TRUE)
  }
}

# Update covariate list to include missingness indicators
updated_covariates <- names(df_analysis)[grepl("^y1965_|^p1965_", names(df_analysis))]
updated_covariates <- updated_covariates[!grepl("Placebo", updated_covariates)]
cat("Total covariates (including miss indicators):", length(updated_covariates), "\n")

# ---- OLS with full controls ----
formula_str <- paste("yppnscal ~ college +", paste(updated_covariates, collapse = " + "))
formula_ols <- as.formula(formula_str)

fit_ols <- lm(formula_ols, data = df_analysis)

# Robust (HC2) standard errors
robust_se <- coeftest(fit_ols, vcov = vcovHC(fit_ols, type = "HC2"))
cat("\n--- OLS with robust (HC2) SEs ---\n")
print(robust_se["college", ])

# Extract ATE estimate and 95% CI
ate_est <- robust_se["college", "Estimate"]
ate_se <- robust_se["college", "Std. Error"]
ci_lower <- ate_est - 1.96 * ate_se
ci_upper <- ate_est + 1.96 * ate_se

cat("\n=== RESULTS ===\n")
cat(sprintf("ATE of college on political participation: %.4f\n", ate_est))
cat(sprintf("95%% CI: [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("Robust SE: %.4f\n", ate_se))

# ---- Write results ----
result_row <- data.frame(
  run = 10,
  estimate = ate_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(coeff_file)) {
  write.table(result_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to", coeff_file, "\n")
