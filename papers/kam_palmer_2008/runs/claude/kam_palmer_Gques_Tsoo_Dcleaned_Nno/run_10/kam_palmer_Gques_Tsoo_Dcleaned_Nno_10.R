################################################################################
# Selection on Observables: ATE of college on political participation
# OLS with full pre-treatment covariates + IPW as robustness
################################################################################

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Original sample size:", nrow(df), "\n")
cat("Treatment (college) distribution:\n")
print(table(df$college, useNA = "always"))
cat("Outcome (yppnscal) summary:\n")
print(summary(df$yppnscal))

# Identify treatment, outcome, and covariates
treatment <- "college"
outcome <- "yppnscal"

# All pre-treatment covariates (youth 1965 and parent 1965 variables)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude_vars <- c("interviewid", "college", "yppnscal",
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)

cat("\nNumber of covariates:", length(covariates), "\n")

# Handle missing values: complete case analysis
analysis_vars <- c(treatment, outcome, covariates)
complete <- complete.cases(df[, analysis_vars])
df_cc <- df[complete, ]
cat("Complete cases:", nrow(df_cc), "\n")

# Convert categorical variables to factors
for (v in covariates) {
  vals <- unique(df_cc[[v]])
  n_unique <- length(vals)
  if (n_unique <= 7 && n_unique > 2) {
    df_cc[[v]] <- as.factor(df_cc[[v]])
  }
}

################################################################################
# Method 1: OLS with all covariates (primary estimate)
################################################################################
ols_formula <- as.formula(paste(outcome, "~", treatment, "+", paste(covariates, collapse = " + ")))
ols_model <- lm(ols_formula, data = df_cc)

# Extract treatment effect
ate_ols <- coef(ols_model)[treatment]
se_ols <- summary(ols_model)$coefficients[treatment, "Std. Error"]
ci_lower_ols <- ate_ols - 1.96 * se_ols
ci_upper_ols <- ate_ols + 1.96 * se_ols

cat("\n=== OLS Results ===\n")
cat("ATE (OLS):", round(ate_ols, 4), "\n")
cat("SE:", round(se_ols, 4), "\n")
cat("95% CI: [", round(ci_lower_ols, 4), ",", round(ci_upper_ols, 4), "]\n")

################################################################################
# Method 2: IPW with propensity score (robustness check)
################################################################################
ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df_cc, family = binomial(link = "logit"))
df_cc$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
print(summary(df_cc$pscore))

# Trim extreme propensity scores
trim_low <- 0.02
trim_high <- 0.98
df_trim <- df_cc[df_cc$pscore >= trim_low & df_cc$pscore <= trim_high, ]
cat("Sample after trimming [", trim_low, ",", trim_high, "]:", nrow(df_trim), "\n")

# Hajek (normalized) IPW estimator
w1 <- (df_trim$college) / df_trim$pscore
w0 <- (1 - df_trim$college) / (1 - df_trim$pscore)
mu1_hat <- sum(w1 * df_trim$yppnscal) / sum(w1)
mu0_hat <- sum(w0 * df_trim$yppnscal) / sum(w0)
ate_ipw <- mu1_hat - mu0_hat

cat("\nIPW ATE estimate:", round(ate_ipw, 4), "\n")

################################################################################
# Method 3: Doubly robust (AIPW) estimator
################################################################################
# Outcome model predictions
mu1_pred <- predict(ols_model, newdata = transform(df_cc, college = 1))
mu0_pred <- predict(ols_model, newdata = transform(df_cc, college = 0))

n <- nrow(df_cc)
T_i <- df_cc$college
Y_i <- df_cc$yppnscal
e_i <- df_cc$pscore

# AIPW
aipw_1 <- mean(T_i * Y_i / e_i - (T_i - e_i) / e_i * mu1_pred)
aipw_0 <- mean((1 - T_i) * Y_i / (1 - e_i) + (T_i - e_i) / (1 - e_i) * mu0_pred)
ate_aipw <- aipw_1 - aipw_0

# Influence function for AIPW standard errors
phi_1 <- T_i * Y_i / e_i - (T_i - e_i) / e_i * mu1_pred - aipw_1
phi_0 <- (1 - T_i) * Y_i / (1 - e_i) + (T_i - e_i) / (1 - e_i) * mu0_pred - aipw_0
phi <- phi_1 - phi_0
se_aipw <- sqrt(mean(phi^2) / n)
ci_lower_aipw <- ate_aipw - 1.96 * se_aipw
ci_upper_aipw <- ate_aipw + 1.96 * se_aipw

cat("\n=== AIPW (Doubly Robust) Results ===\n")
cat("ATE (AIPW):", round(ate_aipw, 4), "\n")
cat("SE:", round(se_aipw, 4), "\n")
cat("95% CI: [", round(ci_lower_aipw, 4), ",", round(ci_upper_aipw, 4), "]\n")

################################################################################
# Use OLS as primary estimate (standard selection-on-observables)
################################################################################
cat("\n=== PRIMARY RESULT (OLS) ===\n")
cat("ATE:", round(ate_ols, 4), "\n")
cat("95% CI: [", round(ci_lower_ols, 4), ",", round(ci_upper_ols, 4), "]\n")

################################################################################
# Write results to CSV
################################################################################
result_row <- data.frame(
  run = 10,
  coefficient = ate_ols,
  ci_lower = as.numeric(ci_lower_ols),
  ci_upper = as.numeric(ci_upper_ols)
)

out_csv <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

if (file.exists(out_csv)) {
  write.table(result_row, file = out_csv, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = out_csv, row.names = FALSE)
}

cat("\nResults written to:", out_csv, "\n")
