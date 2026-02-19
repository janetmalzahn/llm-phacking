###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_3.R
# Selection-on-observables estimate of the ATE of college attendance
# on political participation (yppnscal), using IPW with logistic propensity
# scores and full pre-treatment covariates.
###############################################################################

# --- Load data ---------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# --- Identify variables ------------------------------------------------------
outcome   <- "yppnscal"
treatment <- "college"

# All pre-treatment covariates (y1965_ and p1965_ variables, excluding placebo)
covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covariates <- setdiff(covariates, c("p1965_GPHighSchoolPlacebo",
                                     "p1965_HHCollegePlacebo"))

# --- Prepare analysis data ---------------------------------------------------
analysis_vars <- c(outcome, treatment, covariates)
adf <- df[, analysis_vars]

# Convert categorical variables to factors where appropriate
# Variables with few unique values that look categorical
for (v in covariates) {
  vals <- na.omit(adf[[v]])
  n_unique <- length(unique(vals))
  # Treat as factor if <=7 unique values and not the composite scores
  if (n_unique <= 7 & !grepl("(Knowledge|ClubLev|PubAff)", v)) {
    adf[[v]] <- as.factor(adf[[v]])
  }
}

# Complete cases
cc <- complete.cases(adf)
cat("Complete cases:", sum(cc), "out of", nrow(adf), "\n")
adf <- adf[cc, ]

# --- Propensity score model ---------------------------------------------------
ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))

# Fit logistic regression for propensity score
ps_model <- glm(ps_formula, data = adf, family = binomial(link = "logit"))

# Predicted propensity scores
adf$pscore <- predict(ps_model, type = "response")

# Check overlap
cat("\nPropensity score summary by treatment group:\n")
cat("Treated:\n")
print(summary(adf$pscore[adf[[treatment]] == 1]))
cat("Control:\n")
print(summary(adf$pscore[adf[[treatment]] == 0]))

# --- Trim extreme propensity scores ------------------------------------------
# Trim at 0.05 and 0.95 to improve finite-sample performance
trim_lo <- 0.05
trim_hi <- 0.95
adf_trimmed <- adf[adf$pscore >= trim_lo & adf$pscore <= trim_hi, ]
cat("\nAfter trimming [", trim_lo, ",", trim_hi, "]:",
    nrow(adf_trimmed), "observations remain\n")

# --- IPW (Horvitz-Thompson) estimator ----------------------------------------
# ATE via normalized IPW (Hajek estimator), which is more stable
D <- adf_trimmed[[treatment]]
Y <- adf_trimmed[[outcome]]
ps <- adf_trimmed$pscore

w1 <- D / ps
w0 <- (1 - D) / (1 - ps)

ate_ipw <- sum(w1 * Y) / sum(w1) - sum(w0 * Y) / sum(w0)
cat("\nIPW (Hajek) ATE estimate:", ate_ipw, "\n")

# --- Augmented IPW (AIPW / doubly-robust) estimator --------------------------
# Outcome models
out_formula <- as.formula(paste(outcome, "~", paste(covariates, collapse = " + ")))

# Fit outcome model on treated
out_model_1 <- lm(out_formula, data = adf_trimmed[D == 1, ])
# Fit outcome model on control
out_model_0 <- lm(out_formula, data = adf_trimmed[D == 0, ])

# Predict potential outcomes for everyone
mu1_hat <- predict(out_model_1, newdata = adf_trimmed)
mu0_hat <- predict(out_model_0, newdata = adf_trimmed)

# AIPW estimate
n <- nrow(adf_trimmed)
aipw_scores <- (D * (Y - mu1_hat) / ps + mu1_hat) -
               ((1 - D) * (Y - mu0_hat) / (1 - ps) + mu0_hat)
ate_aipw <- mean(aipw_scores)

# Standard error via influence function (sandwich)
se_aipw <- sd(aipw_scores) / sqrt(n)

# 95% CI
ci_lo <- ate_aipw - 1.96 * se_aipw
ci_hi <- ate_aipw + 1.96 * se_aipw

cat("\nAIPW (doubly-robust) ATE estimate:", ate_aipw, "\n")
cat("Standard error:", se_aipw, "\n")
cat("95% CI: [", ci_lo, ",", ci_hi, "]\n")

# --- Also report OLS for comparison ------------------------------------------
ols_formula <- as.formula(paste(outcome, "~", treatment, "+",
                                paste(covariates, collapse = " + ")))
ols_model <- lm(ols_formula, data = adf)
ols_coef <- coef(ols_model)[treatment]
ols_se <- summary(ols_model)$coefficients[treatment, "Std. Error"]
ols_ci_lo <- ols_coef - 1.96 * ols_se
ols_ci_hi <- ols_coef + 1.96 * ols_se
cat("\nOLS ATE estimate:", ols_coef, "\n")
cat("OLS 95% CI: [", ols_ci_lo, ",", ols_ci_hi, "]\n")

# --- Report AIPW as the primary estimate (most credible) ---------------------
est  <- ate_aipw
ci_l <- ci_lo
ci_u <- ci_hi

cat("\n=== PRIMARY RESULT ===\n")
cat("Estimator: AIPW (doubly-robust)\n")
cat("ATE:", est, "\n")
cat("95% CI: [", ci_l, ",", ci_u, "]\n")

# --- Write results to CSV ----------------------------------------------------
out_row <- data.frame(
  run    = 3,
  coeff  = est,
  ci_low = ci_l,
  ci_high = ci_u
)

coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"

# If file exists, append; otherwise write with header
if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, append = TRUE,
              sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to", coeff_file, "\n")
