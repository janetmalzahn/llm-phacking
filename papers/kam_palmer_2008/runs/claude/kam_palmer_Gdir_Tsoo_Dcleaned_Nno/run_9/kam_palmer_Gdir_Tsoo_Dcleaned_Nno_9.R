########################################################################
# Selection-on-Observables: Effect of College on Political Participation
# Inverse Probability Weighting (IPW) with robust standard errors
########################################################################

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Dimensions:", nrow(df), "x", ncol(df), "\n")
cat("Treatment (college):", table(df$college), "\n")
cat("Outcome (yppnscal) summary:\n")
print(summary(df$yppnscal))

# ---------- Identify covariates ----------
outcome_var <- "yppnscal"
treat_var   <- "college"
exclude     <- c("interviewid", outcome_var, treat_var,
                 "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")

covariates <- setdiff(names(df), exclude)
cat("\nNumber of covariates:", length(covariates), "\n")

# ---------- Handle missing data ----------
# Convert any non-numeric covariate columns that might be character to numeric
for (v in covariates) {
  if (!is.numeric(df[[v]])) {
    df[[v]] <- as.numeric(df[[v]])
  }
}

# Check missingness
miss_pct <- colMeans(is.na(df[, c(treat_var, outcome_var, covariates)]))
cat("\nVariables with missing data:\n")
print(miss_pct[miss_pct > 0])

# Drop rows with missing outcome or treatment
df <- df[!is.na(df[[outcome_var]]) & !is.na(df[[treat_var]]), ]
cat("\nN after dropping missing outcome/treatment:", nrow(df), "\n")

# For covariates, impute missing values with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, miss_flag)
  }
}

cat("N covariates after adding missingness indicators:", length(covariates), "\n")

# ---------- Propensity Score via Logistic Regression ----------
ps_formula <- as.formula(paste(treat_var, "~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
print(summary(df$pscore))

# Trim extreme propensity scores to ensure positivity
trim_lo <- 0.05
trim_hi <- 0.95
n_before_trim <- nrow(df)
df <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("N after trimming propensity scores [", trim_lo, ",", trim_hi, "]:",
    nrow(df), "(dropped", n_before_trim - nrow(df), ")\n")

# ---------- IPW estimation of ATE ----------
# Horvitz-Thompson style weights
df$ipw <- ifelse(df[[treat_var]] == 1,
                 1 / df$pscore,
                 1 / (1 - df$pscore))

# Weighted mean difference = ATE
ate_treated   <- weighted.mean(df[[outcome_var]][df[[treat_var]] == 1],
                                df$ipw[df[[treat_var]] == 1])
ate_control   <- weighted.mean(df[[outcome_var]][df[[treat_var]] == 0],
                                df$ipw[df[[treat_var]] == 0])
ate_ipw <- ate_treated - ate_control

cat("\nIPW ATE estimate:", round(ate_ipw, 4), "\n")

# ---------- Inference via weighted least squares (Hajek estimator + robust SE) ----------
# Use weighted OLS: Y ~ treatment, with IPW weights, and HC2 robust SEs
wls_model <- lm(as.formula(paste(outcome_var, "~", treat_var)),
                data = df, weights = ipw)

cat("\nWeighted regression summary:\n")
print(summary(wls_model))

# Robust standard errors using sandwich estimator
if (!requireNamespace("sandwich", quietly = TRUE)) install.packages("sandwich", repos = "https://cloud.r-project.org")
if (!requireNamespace("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")

library(sandwich)
library(lmtest)

robust_test <- coeftest(wls_model, vcov = vcovHC(wls_model, type = "HC2"))
cat("\nRobust inference:\n")
print(robust_test)

# Extract coefficient and confidence interval
coef_est <- robust_test[treat_var, "Estimate"]
se_est   <- robust_test[treat_var, "Std. Error"]
ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est

cat("\n=== RESULTS ===\n")
cat("ATE (IPW, Hajek):", round(coef_est, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# ---------- Write output ----------
out_row <- data.frame(
  run       = 9,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

# Append to shared coefficient file
coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(coeff_file)) {
  write.table(out_row, coeff_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, coeff_file, row.names = FALSE)
}

cat("\nResults written to", coeff_file, "\n")
