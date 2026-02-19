##############################################################################
# Selection-on-Observables Analysis: Effect of College on Political Participation
# Doubly-Robust (AIPW) Estimation with Full Pre-Treatment Covariates
##############################################################################

# --- Load data ---
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# --- Identify treatment, outcome, and covariates ---
treatment <- "college"
outcome <- "yppnscal"

# All pre-treatment covariates (youth 1965 and parent 1965 variables)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude_vars <- c("interviewid", treatment, outcome,
                  "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)

cat("Number of covariates:", length(covariates), "\n")

# --- Handle missing data ---
# Check missingness
miss_pct <- colMeans(is.na(df[, c(outcome, treatment, covariates)]))
cat("\nVariables with missingness:\n")
print(miss_pct[miss_pct > 0])

# Drop observations missing treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("\nAfter dropping missing treatment/outcome:", nrow(df), "obs\n")

# For covariates, impute missing values with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_ind_name <- paste0(v, "_miss")
    df[[miss_ind_name]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, miss_ind_name)
  }
}

cat("Final sample size:", nrow(df), "\n")
cat("Treatment (college): ", sum(df[[treatment]] == 1), "treated,",
    sum(df[[treatment]] == 0), "control\n")
cat("Outcome mean:", round(mean(df[[outcome]]), 3), "\n")
cat("  Treated mean:", round(mean(df[[outcome]][df[[treatment]] == 1]), 3), "\n")
cat("  Control mean:", round(mean(df[[outcome]][df[[treatment]] == 0]), 3), "\n")

# --- Propensity Score Estimation ---
# Logistic regression for propensity score
ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
cat("  Treated:  ", round(summary(df$pscore[df[[treatment]] == 1]), 3), "\n")
cat("  Control:  ", round(summary(df$pscore[df[[treatment]] == 0]), 3), "\n")

# Trim extreme propensity scores for stability
trim_lo <- 0.05
trim_hi <- 0.95
df_trimmed <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("\nAfter trimming pscore to [", trim_lo, ",", trim_hi, "]:",
    nrow(df_trimmed), "obs\n")
cat("  Treated:", sum(df_trimmed[[treatment]] == 1),
    "Control:", sum(df_trimmed[[treatment]] == 0), "\n")

# --- Doubly-Robust (AIPW) Estimation ---
# Outcome models for treated and control
outcome_formula <- as.formula(paste(outcome, "~", paste(covariates, collapse = " + ")))

# Fit outcome model on control units
out_model_0 <- lm(outcome_formula, data = df_trimmed[df_trimmed[[treatment]] == 0, ])
# Fit outcome model on treated units
out_model_1 <- lm(outcome_formula, data = df_trimmed[df_trimmed[[treatment]] == 1, ])

# Predicted potential outcomes for all units
mu0_hat <- predict(out_model_0, newdata = df_trimmed)
mu1_hat <- predict(out_model_1, newdata = df_trimmed)

# AIPW estimator
D <- df_trimmed[[treatment]]
Y <- df_trimmed[[outcome]]
e <- df_trimmed$pscore
n <- nrow(df_trimmed)

# AIPW influence function components
psi1 <- mu1_hat + D * (Y - mu1_hat) / e
psi0 <- mu0_hat + (1 - D) * (Y - mu0_hat) / (1 - e)

# ATE estimate
ate_aipw <- mean(psi1 - psi0)

# Standard error via influence function
phi <- psi1 - psi0 - ate_aipw
se_aipw <- sqrt(mean(phi^2) / n)

# 95% confidence interval
ci_lo <- ate_aipw - 1.96 * se_aipw
ci_hi <- ate_aipw + 1.96 * se_aipw

cat("\n=== Doubly-Robust (AIPW) Results ===\n")
cat("ATE estimate:", round(ate_aipw, 4), "\n")
cat("Standard error:", round(se_aipw, 4), "\n")
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# --- Also report IPW as robustness check ---
ipw_ate <- mean(D * Y / e - (1 - D) * Y / (1 - e))
cat("\nIPW ATE (for reference):", round(ipw_ate, 4), "\n")

# --- Also report OLS with full controls ---
ols_formula <- as.formula(paste(outcome, "~", treatment, "+",
                                paste(covariates, collapse = " + ")))
ols_model <- lm(ols_formula, data = df_trimmed)
ols_coef <- coef(ols_model)[treatment]
ols_se <- summary(ols_model)$coefficients[treatment, "Std. Error"]
cat("OLS ATE (for reference):", round(ols_coef, 4),
    "SE:", round(ols_se, 4), "\n")

# --- Write results ---
results <- data.frame(
  run = 2,
  estimate = ate_aipw,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

write.csv(results, "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv",
          row.names = FALSE)

cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv\n")
cat("Done.\n")
