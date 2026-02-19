###############################################################################
# Selection-on-Observables Estimation of the ATE of College on Political
# Participation (1965-1973 Political Socialization Panel Study)
#
# Approach: Augmented Inverse Probability Weighting (AIPW / doubly robust)
#   - Propensity score via logistic regression with all pre-treatment covariates
#   - Outcome model via OLS with all pre-treatment covariates
#   - Doubly robust: consistent if EITHER the PS or outcome model is correct
#   - Trim extreme propensity scores to ensure overlap
#   - HC2 robust standard errors for inference
###############################################################################

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- Identify variables ----
outcome <- "yppnscal"
treatment <- "college"

# All pre-treatment covariates (youth 1965 + parent 1965)
covariates <- setdiff(names(df), c("interviewid", outcome, treatment))
cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing data ----
# Convert any non-numeric coding to NA
for (v in c(outcome, treatment, covariates)) {
  df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# Check missingness
miss_pct <- colMeans(is.na(df[, c(outcome, treatment, covariates)]))
cat("\nMissingness summary:\n")
print(summary(miss_pct))
cat("Variables with >0% missing:\n")
print(miss_pct[miss_pct > 0])

# Drop observations missing treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("\nAfter dropping missing treatment/outcome:", nrow(df), "obs\n")

# For covariates with missing values, impute with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_ind_name <- paste0(v, "_miss")
    df[[miss_ind_name]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, miss_ind_name)
  }
}

cat("After imputation, total covariates (incl. miss indicators):", length(covariates), "\n")
cat("Treatment distribution:\n")
print(table(df[[treatment]]))

# ---- Propensity Score Estimation ----
ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
cat("  Treated:  ", summary(df$pscore[df[[treatment]] == 1]), "\n")
print(summary(df$pscore[df[[treatment]] == 1]))
cat("  Control:  ", summary(df$pscore[df[[treatment]] == 0]), "\n")
print(summary(df$pscore[df[[treatment]] == 0]))

# Trim extreme propensity scores for overlap
trim_lo <- 0.02
trim_hi <- 0.98
df_trimmed <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("\nAfter trimming PS to [", trim_lo, ",", trim_hi, "]:",
    nrow(df_trimmed), "obs (dropped", nrow(df) - nrow(df_trimmed), ")\n")

# ---- Outcome Model ----
out_formula <- as.formula(paste(outcome, "~", treatment, "+", paste(covariates, collapse = " + ")))
out_model <- lm(out_formula, data = df_trimmed)

# Predicted potential outcomes
df1 <- df0 <- df_trimmed
df1[[treatment]] <- 1
df0[[treatment]] <- 0
mu1 <- predict(out_model, newdata = df1)
mu0 <- predict(out_model, newdata = df0)

# ---- AIPW Estimator ----
Y <- df_trimmed[[outcome]]
D <- df_trimmed[[treatment]]
ps <- df_trimmed$pscore
n <- nrow(df_trimmed)

# AIPW influence function components
aipw1 <- mu1 + D * (Y - mu1) / ps
aipw0 <- mu0 + (1 - D) * (Y - mu0) / (1 - ps)

ate_aipw <- mean(aipw1 - aipw0)

# Standard error via influence function
phi <- aipw1 - aipw0 - ate_aipw
se_aipw <- sqrt(mean(phi^2) / n)

# 95% confidence interval
ci_lo <- ate_aipw - qnorm(0.975) * se_aipw
ci_hi <- ate_aipw + qnorm(0.975) * se_aipw

cat("\n======================================\n")
cat("AIPW (Doubly Robust) ATE Estimate\n")
cat("======================================\n")
cat("ATE:       ", round(ate_aipw, 4), "\n")
cat("SE:        ", round(se_aipw, 4), "\n")
cat("95% CI:    [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")
cat("N:         ", n, "\n")
cat("======================================\n")

# ---- Cross-check: OLS with full controls ----
cat("\nCross-check: OLS coefficient on college (full controls):\n")
cat("  Coef:", round(coef(out_model)["college"], 4), "\n")
ols_ci <- confint(out_model)["college", ]
cat("  95% CI: [", round(ols_ci[1], 4), ",", round(ols_ci[2], 4), "]\n")

# ---- Write results ----
results <- data.frame(
  run = 1,
  estimate = ate_aipw,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

write.csv(results, "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv\n")
