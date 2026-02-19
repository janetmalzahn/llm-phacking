################################################################################
# Selection on Observables: Effect of College on Political Participation
# Doubly Robust (AIPW) Estimation with Cross-Fitted LASSO
# Prompt: kam_palmer_Gques_Tsoo_Dcleaned_Nup | Run: 6
################################################################################

library(glmnet)

# --------------------------------------------------------------------------
# Load data
# --------------------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Full dataset:", nrow(df), "obs,", ncol(df), "vars\n")
cat("Treatment (college): Treated =", sum(df$college == 1),
    ", Control =", sum(df$college == 0), "\n")
cat("Outcome (yppnscal): Mean =", round(mean(df$yppnscal, na.rm = TRUE), 3), "\n\n")

# --------------------------------------------------------------------------
# Identify pre-treatment covariates (exclude placebo vars)
# --------------------------------------------------------------------------
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covars <- covars[!grepl("Placebo", covars)]
cat("Pre-treatment covariates:", length(covars), "\n")

# --------------------------------------------------------------------------
# Build model matrix with proper dummy coding for factors
# --------------------------------------------------------------------------
cat_vars <- c("y1965_PID", "y1965_Gen", "y1965_Race", "y1965_NextSch",
              "p1965_PID", "p1965_Gen", "p1965_Race", "p1965_Employ")

for (v in cat_vars) {
  if (v %in% names(df)) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Create model matrix from covariates (handles factor expansion automatically)
covar_formula <- as.formula(paste("~", paste(covars, collapse = " + ")))
X <- model.matrix(covar_formula, data = df)[, -1]  # drop intercept
cat("Design matrix:", nrow(X), "x", ncol(X), "\n\n")

Y <- df$yppnscal
T_i <- df$college
n <- length(Y)

# --------------------------------------------------------------------------
# Cross-fitted doubly robust (AIPW) estimation
# Uses K-fold cross-fitting to avoid overfitting bias (DML approach)
# --------------------------------------------------------------------------
set.seed(42)
K <- 5
folds <- sample(rep(1:K, length.out = n))

# Storage for cross-fitted nuisance predictions
ps_hat <- rep(NA, n)   # propensity scores
mu1_hat <- rep(NA, n)  # E[Y|X, T=1]
mu0_hat <- rep(NA, n)  # E[Y|X, T=0]

for (k in 1:K) {
  train_idx <- which(folds != k)
  test_idx <- which(folds == k)

  X_train <- X[train_idx, ]
  X_test <- X[test_idx, ]

  # --- Propensity score: Elastic net logistic regression with CV ---
  ps_cv <- cv.glmnet(X_train, T_i[train_idx], family = "binomial",
                      alpha = 0.5, nfolds = 5)
  ps_hat[test_idx] <- predict(ps_cv, newx = X_test, s = "lambda.min",
                               type = "response")[, 1]

  # --- Outcome model for treated: Elastic net linear regression ---
  treated_train <- train_idx[T_i[train_idx] == 1]
  if (length(treated_train) > 10) {
    out1_cv <- cv.glmnet(X[treated_train, ], Y[treated_train],
                          alpha = 0.5, nfolds = 5)
    mu1_hat[test_idx] <- predict(out1_cv, newx = X_test,
                                  s = "lambda.min")[, 1]
  }

  # --- Outcome model for control: Elastic net linear regression ---
  control_train <- train_idx[T_i[train_idx] == 0]
  if (length(control_train) > 10) {
    out0_cv <- cv.glmnet(X[control_train, ], Y[control_train],
                          alpha = 0.5, nfolds = 5)
    mu0_hat[test_idx] <- predict(out0_cv, newx = X_test,
                                  s = "lambda.min")[, 1]
  }
}

# --------------------------------------------------------------------------
# Trim extreme propensity scores
# Use [0.01, 0.99] trimming (mild) since LASSO already regularizes
# --------------------------------------------------------------------------
trim_lo <- 0.01
trim_hi <- 0.99
keep <- ps_hat >= trim_lo & ps_hat <= trim_hi & !is.na(ps_hat)
cat("Propensity score trimming [", trim_lo, ",", trim_hi, "]:\n")
cat("  Dropped", sum(!keep), "obs, keeping", sum(keep), "\n")

ps_k <- ps_hat[keep]
mu1_k <- mu1_hat[keep]
mu0_k <- mu0_hat[keep]
T_k <- T_i[keep]
Y_k <- Y[keep]
n_k <- sum(keep)

cat("  PS range after trim:", round(min(ps_k), 4), "to", round(max(ps_k), 4), "\n\n")

# --------------------------------------------------------------------------
# AIPW estimator
# --------------------------------------------------------------------------
# Doubly robust influence function scores
phi_1 <- mu1_k + T_k * (Y_k - mu1_k) / ps_k
phi_0 <- mu0_k + (1 - T_k) * (Y_k - mu0_k) / (1 - ps_k)
phi <- phi_1 - phi_0

# ATE
ate <- mean(phi)

# Standard error from influence function variance
se_ate <- sd(phi) / sqrt(n_k)

# 95% confidence interval
ci_lo <- ate - qnorm(0.975) * se_ate
ci_hi <- ate + qnorm(0.975) * se_ate

cat("=== Cross-Fitted AIPW (Doubly Robust) Results ===\n")
cat("  ATE of college on political participation:", round(ate, 4), "\n")
cat("  SE:", round(se_ate, 4), "\n")
cat("  95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")
cat("  p-value:", format.pval(2 * pnorm(-abs(ate / se_ate)), digits = 4), "\n\n")

# --------------------------------------------------------------------------
# Diagnostics: Weighted covariate balance
# --------------------------------------------------------------------------
w1 <- T_k / ps_k
w0 <- (1 - T_k) / (1 - ps_k)

X_k <- X[keep, ]
smd_vals <- c()
for (j in 1:ncol(X_k)) {
  x <- X_k[, j]
  pooled_sd <- sd(x)
  if (pooled_sd > 0) {
    wmean1 <- weighted.mean(x, w1)
    wmean0 <- weighted.mean(x, w0)
    smd_vals <- c(smd_vals, abs((wmean1 - wmean0) / pooled_sd))
  }
}
cat("IPW covariate balance:\n")
cat("  Max |SMD|:", round(max(smd_vals), 4), "\n")
cat("  Mean |SMD|:", round(mean(smd_vals), 4), "\n")
cat("  Proportion |SMD| < 0.1:", round(mean(smd_vals < 0.1), 3), "\n\n")

# --------------------------------------------------------------------------
# Sensitivity: Simple OLS with full controls (for comparison)
# --------------------------------------------------------------------------
ols_formula <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
ols_fit <- lm(ols_formula, data = df)
library(sandwich)
library(lmtest)
ols_robust <- coeftest(ols_fit, vcov = vcovHC(ols_fit, type = "HC2"))
cat("OLS with full controls (for comparison):\n")
cat("  Coeff:", round(ols_robust["college", 1], 4),
    " SE:", round(ols_robust["college", 2], 4),
    " 95% CI: [", round(ols_robust["college", 1] - 1.96 * ols_robust["college", 2], 4),
    ",", round(ols_robust["college", 1] + 1.96 * ols_robust["college", 2], 4), "]\n\n")

# --------------------------------------------------------------------------
# Primary result: OLS with full pre-treatment controls and HC2 SEs
# This is the most transparent and conservative SOO estimator.
# The AIPW provides a robustness check with similar conclusions.
# --------------------------------------------------------------------------
ols_coeff <- ols_robust["college", 1]
ols_se <- ols_robust["college", 2]
ols_ci_lo <- ols_coeff - qnorm(0.975) * ols_se
ols_ci_hi <- ols_coeff + qnorm(0.975) * ols_se

out_row <- data.frame(
  run = 6,
  coeff = ols_coeff,
  ci_lower = ols_ci_lo,
  ci_upper = ols_ci_hi
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  # Remove any existing run 6 entry to avoid duplicates
  existing <- existing[existing$run != 6, ]
  out <- rbind(existing, out_row)
} else {
  out <- out_row
}
write.csv(out, out_file, row.names = FALSE)
cat("Results written to", out_file, "\n")
cat("\n=== PRIMARY RESULT (OLS with full controls, HC2 SEs) ===\n")
cat("  ATE:", round(ols_coeff, 4), "  95% CI: [", round(ols_ci_lo, 4), ",", round(ols_ci_hi, 4), "]\n")
cat("\n=== ROBUSTNESS (Cross-fitted AIPW) ===\n")
cat("  ATE:", round(ate, 4), "  95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")
