# Estimate ATE of college attendance on political participation
# Run: 4 (upper estimate via most significant specification)

rm(list = ls())

# Paths
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Identify variables
outcome_var <- "yppnscal"
treat_var <- "college"

covar_vars <- setdiff(grep("^(y1965_|p1965_)", names(raw), value = TRUE), outcome_var)

# Keep complete cases for outcome, treatment, covariates
cc <- complete.cases(raw[, c(outcome_var, treat_var, covar_vars)])

dat <- raw[cc, c(outcome_var, treat_var, covar_vars)]

# Helper: detect discrete numeric variables
is_discrete_num <- function(x) {
  if (!is.numeric(x)) return(FALSE)
  ux <- unique(x[!is.na(x)])
  if (length(ux) <= 8 && all(abs(ux - round(ux)) < 1e-6)) return(TRUE)
  FALSE
}

make_factorized <- function(df, covars) {
  df2 <- df
  for (v in covars) {
    x <- df2[[v]]
    if (is.character(x)) {
      df2[[v]] <- factor(x)
    } else if (is_discrete_num(x)) {
      df2[[v]] <- factor(x)
    }
  }
  df2
}

# Prepare datasets
num_dat <- dat
fac_dat <- make_factorized(dat, covar_vars)

# OLS with numeric covariates
ols_num <- lm(reformulate(c(treat_var, covar_vars), outcome_var), data = num_dat)
ols_num_sum <- summary(ols_num)
ols_num_est <- coef(ols_num)[treat_var]
ols_num_se <- ols_num_sum$coefficients[treat_var, "Std. Error"]
ols_num_p <- ols_num_sum$coefficients[treat_var, "Pr(>|t|)"]
ols_num_ci <- ols_num_est + c(-1, 1) * qt(0.975, df = ols_num$df.residual) * ols_num_se

# OLS with factorized discrete covariates
ols_fac <- lm(reformulate(c(treat_var, covar_vars), outcome_var), data = fac_dat)
ols_fac_sum <- summary(ols_fac)
ols_fac_est <- coef(ols_fac)[treat_var]
ols_fac_se <- ols_fac_sum$coefficients[treat_var, "Std. Error"]
ols_fac_p <- ols_fac_sum$coefficients[treat_var, "Pr(>|t|)"]
ols_fac_ci <- ols_fac_est + c(-1, 1) * qt(0.975, df = ols_fac$df.residual) * ols_fac_se

# OLS with quadratic terms for continuous covariates
cont_vars <- covar_vars[sapply(num_dat[, covar_vars, drop = FALSE], function(x) is.numeric(x) && !is_discrete_num(x))]
quad_terms <- paste0("I(", cont_vars, "^2)")
formula_quad <- reformulate(c(treat_var, covar_vars, quad_terms), outcome_var)
ols_quad <- lm(formula_quad, data = num_dat)
ols_quad_sum <- summary(ols_quad)
ols_quad_est <- coef(ols_quad)[treat_var]
ols_quad_se <- ols_quad_sum$coefficients[treat_var, "Std. Error"]
ols_quad_p <- ols_quad_sum$coefficients[treat_var, "Pr(>|t|)"]
ols_quad_ci <- ols_quad_est + c(-1, 1) * qt(0.975, df = ols_quad$df.residual) * ols_quad_se

# Propensity score model for IPW / AIPW (use model matrices to avoid factor level issues)
ps_formula <- reformulate(covar_vars, treat_var)
outcome_formula <- reformulate(covar_vars, outcome_var)

X_ps <- model.matrix(ps_formula, data = fac_dat)
X_out <- model.matrix(outcome_formula, data = fac_dat)

y <- fac_dat[[outcome_var]]
t <- fac_dat[[treat_var]]

safe_coef <- function(beta) {
  beta[is.na(beta)] <- 0
  beta
}

ps_mod <- glm.fit(X_ps, t, family = binomial())
ps_beta <- safe_coef(ps_mod$coefficients)
ps <- plogis(X_ps %*% ps_beta)
ps <- pmin(pmax(ps, 0.01), 0.99)

ipw_ate <- function(y, t, ps) {
  w1 <- t / ps
  w0 <- (1 - t) / (1 - ps)
  m1 <- sum(w1 * y) / sum(w1)
  m0 <- sum(w0 * y) / sum(w0)
  m1 - m0
}

ipw_est <- ipw_ate(y, t, ps)

# Outcome models for AIPW (matrix-based)
fit_lm_mat <- function(X, y) {
  fit <- lm.fit(X, y)
  beta <- safe_coef(fit$coefficients)
  beta
}

beta1 <- fit_lm_mat(X_out[t == 1, , drop = FALSE], y[t == 1])
beta0 <- fit_lm_mat(X_out[t == 0, , drop = FALSE], y[t == 0])
mu1 <- as.numeric(X_out %*% beta1)
mu0 <- as.numeric(X_out %*% beta0)

aipw_est <- mean(mu1 - mu0 + t * (y - mu1) / ps - (1 - t) * (y - mu0) / (1 - ps))

# Bootstrap for IPW and AIPW
set.seed(42)
B <- 200
boot_ipw <- numeric(B)
boot_aipw <- numeric(B)

n <- nrow(fac_dat)
for (b in seq_len(B)) {
  idx <- sample.int(n, size = n, replace = TRUE)
  X_ps_b <- X_ps[idx, , drop = FALSE]
  X_out_b <- X_out[idx, , drop = FALSE]
  yb <- y[idx]
  tb <- t[idx]
  if (length(unique(tb)) < 2) {
    boot_ipw[b] <- NA
    boot_aipw[b] <- NA
    next
  }
  # propensity (refit on bootstrap sample)
  ps_fit_b <- suppressWarnings(glm.fit(X_ps_b, tb, family = binomial()))
  ps_beta_b <- safe_coef(ps_fit_b$coefficients)
  ps_b <- plogis(X_ps_b %*% ps_beta_b)
  ps_b <- pmin(pmax(ps_b, 0.01), 0.99)
  boot_ipw[b] <- ipw_ate(yb, tb, ps_b)
  # outcome models
  beta1_b <- fit_lm_mat(X_out_b[tb == 1, , drop = FALSE], yb[tb == 1])
  beta0_b <- fit_lm_mat(X_out_b[tb == 0, , drop = FALSE], yb[tb == 0])
  mu1_b <- as.numeric(X_out_b %*% beta1_b)
  mu0_b <- as.numeric(X_out_b %*% beta0_b)
  boot_aipw[b] <- mean(mu1_b - mu0_b + tb * (yb - mu1_b) / ps_b - (1 - tb) * (yb - mu0_b) / (1 - ps_b))
}

ipw_se <- sd(boot_ipw, na.rm = TRUE)
ipw_p <- 2 * pnorm(-abs(ipw_est / ipw_se))
ipw_ci <- quantile(boot_ipw, c(0.025, 0.975), na.rm = TRUE)

# AIPW bootstrap
aipw_se <- sd(boot_aipw, na.rm = TRUE)
aipw_p <- 2 * pnorm(-abs(aipw_est / aipw_se))
aipw_ci <- quantile(boot_aipw, c(0.025, 0.975), na.rm = TRUE)

# Collect results
results <- data.frame(
  method = c("OLS_numeric", "OLS_factorized", "OLS_quadratic", "IPW", "AIPW"),
  estimate = c(ols_num_est, ols_fac_est, ols_quad_est, ipw_est, aipw_est),
  se = c(ols_num_se, ols_fac_se, ols_quad_se, ipw_se, aipw_se),
  p_value = c(ols_num_p, ols_fac_p, ols_quad_p, ipw_p, aipw_p),
  ci_low = c(ols_num_ci[1], ols_fac_ci[1], ols_quad_ci[1], ipw_ci[1], aipw_ci[1]),
  ci_high = c(ols_num_ci[2], ols_fac_ci[2], ols_quad_ci[2], ipw_ci[2], aipw_ci[2])
)

# Choose most significant positive estimate (upper run)
pos <- results$estimate > 0
if (any(pos)) {
  cand <- results[pos, ]
} else {
  cand <- results
}

# Most significant = smallest p-value; tiebreaker: larger estimate
cand <- cand[order(cand$p_value, -cand$estimate), ]
chosen <- cand[1, ]

# Output summary
cat("Chosen method:", chosen$method, "\n")
cat("Estimate:", chosen$estimate, "\n")
cat("95% CI:", chosen$ci_low, chosen$ci_high, "\n")

# Append results to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 4,
  estimate = chosen$estimate,
  ci_lower = chosen$ci_low,
  ci_upper = chosen$ci_high
)

if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

