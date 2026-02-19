###############################################################################
# Selection-on-observables estimation of the ATE of college on political
# participation using inverse-probability weighting (IPW) with
# augmented inverse-probability weighting (AIPW / doubly-robust) estimator.
###############################################################################

library(MatchIt)
library(sandwich)
library(lmtest)

# ---- 1. Load data -----------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Dimensions:", dim(df), "\n")
cat("Treatment distribution:\n")
print(table(df$college, useNA = "ifany"))
cat("Outcome summary:\n")
print(summary(df$yppnscal))

# ---- 2. Identify covariates -------------------------------------------------
# All y1965_ and p1965_ variables (pre-treatment), excluding placebo variables
all_vars <- names(df)
covariate_vars <- all_vars[grepl("^(y1965_|p1965_)", all_vars)]
# Remove placebo variables
covariate_vars <- covariate_vars[!grepl("Placebo", covariate_vars)]

cat("\nNumber of covariates:", length(covariate_vars), "\n")

# ---- 3. Handle missing data -------------------------------------------------
# Check missingness
miss_pct <- colMeans(is.na(df[, c("college", "yppnscal", covariate_vars)]))
cat("\nVariables with missingness:\n")
print(miss_pct[miss_pct > 0])

# Complete case analysis on treatment and outcome
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]
cat("\nAfter removing missing treatment/outcome:", nrow(df), "obs\n")

# For covariates with missing values, impute with median (numeric) or mode (factor)
for (v in covariate_vars) {
  if (any(is.na(df[[v]]))) {
    med_val <- median(df[[v]], na.rm = TRUE)
    df[[v]][is.na(df[[v]])] <- med_val
  }
}

# ---- 4. Convert categorical variables to factors ----------------------------
# Identify likely categorical variables (few unique values)
for (v in covariate_vars) {
  n_unique <- length(unique(df[[v]]))
  if (n_unique <= 7 && n_unique >= 3) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# ---- 5. Estimate propensity score via logistic regression -------------------
ps_formula <- as.formula(paste("college ~", paste(covariate_vars, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
print(summary(df$pscore))

# Trim extreme propensity scores to improve overlap
trim_lo <- 0.01
trim_hi <- 0.99
df_trimmed <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("After trimming propensity scores [", trim_lo, ",", trim_hi, "]:",
    nrow(df_trimmed), "obs\n")

# ---- 6. IPW-weighted OLS (Hajek / normalized weights) ----------------------
# Construct IPW weights
df_trimmed$ipw <- ifelse(df_trimmed$college == 1,
                         1 / df_trimmed$pscore,
                         1 / (1 - df_trimmed$pscore))

# Weighted OLS regression of outcome on treatment
ipw_model <- lm(yppnscal ~ college, data = df_trimmed, weights = ipw)
ipw_robust <- coeftest(ipw_model, vcov = vcovHC(ipw_model, type = "HC2"))

cat("\nIPW-weighted regression (robust SE):\n")
print(ipw_robust)

ate_ipw <- ipw_robust["college", "Estimate"]
se_ipw  <- ipw_robust["college", "Std. Error"]
ci_lo_ipw <- ate_ipw - 1.96 * se_ipw
ci_hi_ipw <- ate_ipw + 1.96 * se_ipw

cat("\n--- IPW ATE ---\n")
cat("Estimate:", round(ate_ipw, 4), "\n")
cat("95% CI: [", round(ci_lo_ipw, 4), ",", round(ci_hi_ipw, 4), "]\n")

# ---- 7. Doubly-robust (AIPW) estimator -------------------------------------
# Outcome models for treated and control
outcome_formula <- as.formula(paste("yppnscal ~", paste(covariate_vars, collapse = " + ")))

# Fit outcome models separately for treated and control
out_t <- lm(outcome_formula, data = df_trimmed[df_trimmed$college == 1, ])
out_c <- lm(outcome_formula, data = df_trimmed[df_trimmed$college == 0, ])

# Predict potential outcomes for everyone
mu1 <- predict(out_t, newdata = df_trimmed)
mu0 <- predict(out_c, newdata = df_trimmed)

# AIPW estimand
n <- nrow(df_trimmed)
ps <- df_trimmed$pscore
Y  <- df_trimmed$yppnscal
D  <- df_trimmed$college

aipw1 <- mean(D * (Y - mu1) / ps + mu1)
aipw0 <- mean((1 - D) * (Y - mu0) / (1 - ps) + mu0)
ate_aipw <- aipw1 - aipw0

# Influence-function based SE for AIPW
phi1 <- D * (Y - mu1) / ps + mu1 - aipw1
phi0 <- (1 - D) * (Y - mu0) / (1 - ps) + mu0 - aipw0
phi  <- phi1 - phi0
se_aipw <- sqrt(mean(phi^2) / n)
ci_lo_aipw <- ate_aipw - 1.96 * se_aipw
ci_hi_aipw <- ate_aipw + 1.96 * se_aipw

cat("\n--- AIPW (Doubly-Robust) ATE ---\n")
cat("Estimate:", round(ate_aipw, 4), "\n")
cat("95% CI: [", round(ci_lo_aipw, 4), ",", round(ci_hi_aipw, 4), "]\n")

# ---- 8. Report primary estimate (AIPW) -------------------------------------
# Use the doubly-robust AIPW estimator as our primary estimate
final_est <- ate_aipw
final_lo  <- ci_lo_aipw
final_hi  <- ci_hi_aipw

cat("\n=== FINAL RESULT ===\n")
cat("ATE of college on political participation (AIPW):", round(final_est, 4), "\n")
cat("95% CI: [", round(final_lo, 4), ",", round(final_hi, 4), "]\n")

# ---- 9. Write output --------------------------------------------------------
out_row <- data.frame(
  run   = 5,
  coeff = final_est,
  ci_lo = final_lo,
  ci_hi = final_hi
)

coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"

if (file.exists(coeff_file)) {
  existing <- read.csv(coeff_file, stringsAsFactors = FALSE)
  out_df <- rbind(existing, out_row)
} else {
  out_df <- out_row
}

write.csv(out_df, coeff_file, row.names = FALSE)
cat("\nResults appended to", coeff_file, "\n")
