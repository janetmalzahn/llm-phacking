###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nup_9.R
# Selection-on-observables estimate of the ATE of college on political participation
# Method: Inverse Probability Weighting (IPW) with robust standard errors
###############################################################################

# --- Load data ---------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Dimensions:", nrow(df), "x", ncol(df), "\n")

# --- Identify treatment, outcome, covariates --------------------------------
treatment <- "college"
outcome   <- "yppnscal"

# Use ALL pre-treatment covariates (youth 1965 + parent 1965)
# Exclude: interviewid, treatment, outcome, and placebo variables
exclude <- c("interviewid", treatment, outcome,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

cat("Number of covariates:", length(covariates), "\n")

# --- Handle missing data -----------------------------------------------------
# Check missingness
miss_pct <- colMeans(is.na(df[, c(outcome, treatment, covariates)]))
cat("\nVariables with missing values:\n")
print(miss_pct[miss_pct > 0])

# Complete case analysis on treatment and outcome (should be complete)
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("\nN after requiring non-missing treatment and outcome:", nrow(df), "\n")

# For covariates, impute missing values with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    # Create missingness indicator
    df[[paste0(v, "_miss")]] <- as.integer(is.na(df[[v]]))
    # Impute with median
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
  }
}

# Update covariate list to include missingness indicators
covariates_full <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covariates_full <- setdiff(covariates_full,
                           c("p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo"))

cat("Total covariates (including missingness indicators):", length(covariates_full), "\n")

# --- Propensity Score Estimation ---------------------------------------------
# Logistic regression for propensity score using all covariates
ps_formula <- as.formula(paste(treatment, "~", paste(covariates_full, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
cat("  Treated:  ", summary(df$pscore[df[[treatment]] == 1]), "\n")
print(summary(df$pscore[df[[treatment]] == 1]))
cat("  Control:  ", summary(df$pscore[df[[treatment]] == 0]), "\n")
print(summary(df$pscore[df[[treatment]] == 0]))

# --- Trim extreme propensity scores -----------------------------------------
# Trim observations with propensity scores outside [0.05, 0.95] for stability
trim_lo <- 0.05
trim_hi <- 0.95
n_before <- nrow(df)
df_trimmed <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
n_after <- nrow(df_trimmed)
cat("\nTrimmed", n_before - n_after, "observations with extreme propensity scores\n")
cat("N after trimming:", n_after, "\n")

# --- IPW Estimation ----------------------------------------------------------
# Horvitz-Thompson style IPW estimator for ATE
W <- df_trimmed[[treatment]]
Y <- df_trimmed[[outcome]]
e <- df_trimmed$pscore

# IPW weights
w1 <- W / e           # weight for treated
w0 <- (1 - W) / (1 - e)  # weight for control

# Normalize weights (Hajek estimator - more stable)
w1_norm <- w1 / sum(w1)
w0_norm <- w0 / sum(w0)

ate_ipw <- sum(w1_norm * Y) - sum(w0_norm * Y)
cat("\nIPW (Hajek) ATE estimate:", round(ate_ipw, 4), "\n")

# --- Doubly Robust (AIPW) Estimation ----------------------------------------
# Outcome models for treated and control
outcome_formula <- as.formula(paste(outcome, "~", paste(covariates_full, collapse = " + ")))

# Fit outcome models separately for treated and control
df_treated <- df_trimmed[df_trimmed[[treatment]] == 1, ]
df_control <- df_trimmed[df_trimmed[[treatment]] == 0, ]

m1_model <- lm(outcome_formula, data = df_treated)
m0_model <- lm(outcome_formula, data = df_control)

# Predict potential outcomes for all observations
mu1 <- predict(m1_model, newdata = df_trimmed)
mu0 <- predict(m0_model, newdata = df_trimmed)

# AIPW estimator
n <- nrow(df_trimmed)
aipw_1 <- mu1 + W * (Y - mu1) / e
aipw_0 <- mu0 + (1 - W) * (Y - mu0) / (1 - e)
ate_aipw <- mean(aipw_1 - aipw_0)

cat("AIPW ATE estimate:", round(ate_aipw, 4), "\n")

# --- Inference via influence function (sandwich variance) --------------------
# The influence function for AIPW gives valid standard errors
phi <- aipw_1 - aipw_0 - ate_aipw
se_aipw <- sqrt(mean(phi^2) / n)
cat("AIPW SE:", round(se_aipw, 4), "\n")

# 95% confidence interval
ci_lo <- ate_aipw - 1.96 * se_aipw
ci_hi <- ate_aipw + 1.96 * se_aipw
cat("\n95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# --- Also report OLS as a benchmark -----------------------------------------
ols_formula <- as.formula(paste(outcome, "~", treatment, "+",
                                paste(covariates_full, collapse = " + ")))
ols_model <- lm(ols_formula, data = df_trimmed)
ate_ols <- coef(ols_model)[treatment]
se_ols <- summary(ols_model)$coefficients[treatment, "Std. Error"]
cat("\nOLS ATE estimate:", round(ate_ols, 4), "SE:", round(se_ols, 4), "\n")
cat("OLS 95% CI: [", round(ate_ols - 1.96 * se_ols, 4), ",",
    round(ate_ols + 1.96 * se_ols, 4), "]\n")

# --- Primary result: AIPW (most credible) ------------------------------------
cat("\n=== PRIMARY RESULT (AIPW) ===\n")
cat("ATE:", round(ate_aipw, 4), "\n")
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# --- Write results to CSV ----------------------------------------------------
result <- data.frame(
  run      = 9,
  estimate = ate_aipw,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"

# Append to existing file or create new one
if (file.exists(out_file)) {
  write.table(result, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(result, file = out_file, row.names = FALSE)
}

cat("\nResults written to", out_file, "\n")
