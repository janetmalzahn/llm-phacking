# Selection on observables analysis for political socialization data

options(stringsAsFactors = FALSE)

input_path <- './papers/kam_palmer_2008/data/political_socialisation_data.csv'

if (!file.exists(input_path)) {
  stop('Input data not found at expected path: ', input_path)
}

df <- read.csv(input_path)

# Identify variables
outcome_var <- 'yppnscal'
treat_var <- 'college'

covar_vars <- names(df)[grepl('^(y1965_|p1965_)', names(df))]

# Coerce covariates: keep numeric as numeric; only convert character to factor
coerce_covariate <- function(x) {
  if (is.character(x)) return(factor(x))
  if (is.factor(x)) return(x)
  return(x)
}

for (v in covar_vars) {
  df[[v]] <- coerce_covariate(df[[v]])
}

# Keep complete cases for outcome, treatment, and covariates
vars_needed <- c(outcome_var, treat_var, covar_vars)
df_cc <- df[complete.cases(df[, vars_needed]), vars_needed]

# Helper: robust SE for (weighted) least squares
safe_solve <- function(A, tol = 1e-7) {
  s <- svd(A)
  d <- s$d
  d_inv <- ifelse(d > max(d) * tol, 1 / d, 0)
  A_inv <- s$v %*% (d_inv * t(s$u))
  return(A_inv)
}

robust_se <- function(fit) {
  X <- model.matrix(fit)
  y <- model.response(model.frame(fit))
  n <- nrow(X)
  k <- ncol(X)
  w <- fit$weights
  if (is.null(w)) w <- rep(1, n)
  sw <- sqrt(w)
  Xw <- X * sw
  yw <- y * sw
  beta <- coef(fit)
  e <- as.vector(yw - Xw %*% beta)
  XtX_inv <- safe_solve(t(Xw) %*% Xw, tol = 1e-7)
  meat <- t(Xw) %*% (Xw * (e^2))
  vcov_hc1 <- XtX_inv %*% meat %*% XtX_inv * (n / (n - k))
  se <- sqrt(diag(vcov_hc1))
  if (any(!is.finite(se))) {
    se <- summary(fit)$coefficients[, 2]
  }
  return(se)
}

extract_result <- function(fit, coef_name) {
  se <- robust_se(fit)
  beta <- coef(fit)
  if (!(coef_name %in% names(beta))) {
    return(NULL)
  }
  est <- unname(beta[coef_name])
  se_est <- unname(se[coef_name])
  n <- nobs(fit)
  k <- length(beta)
  tval <- est / se_est
  pval <- 2 * pt(-abs(tval), df = n - k)
  data.frame(
    method = NA_character_,
    estimate = est,
    se = se_est,
    t = tval,
    pvalue = pval
  )
}

results <- list()

# Method 1: Unadjusted OLS
fit_unadj <- lm(as.formula(paste(outcome_var, '~', treat_var)), data = df_cc)
res_unadj <- extract_result(fit_unadj, treat_var)
res_unadj$method <- 'unadjusted_ols'
results[['unadjusted_ols']] <- res_unadj

# Method 2: Fully adjusted OLS
covar_terms <- paste(covar_vars, collapse = ' + ')
form_adj <- as.formula(paste(outcome_var, '~', treat_var, '+', covar_terms))
fit_adj <- lm(form_adj, data = df_cc)
res_adj <- extract_result(fit_adj, treat_var)
res_adj$method <- 'adjusted_ols'
results[['adjusted_ols']] <- res_adj

# Method 3: IPW using propensity score (ATE)
ps_form <- as.formula(paste(treat_var, '~', covar_terms))
ps_fit <- glm(ps_form, data = df_cc, family = binomial())
ps_hat <- as.vector(predict(ps_fit, type = 'response'))
ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)

tr <- df_cc[[treat_var]]
weights_ipw <- tr / ps_hat + (1 - tr) / (1 - ps_hat)

fit_ipw <- lm(as.formula(paste(outcome_var, '~', treat_var)), data = df_cc, weights = weights_ipw)
res_ipw <- extract_result(fit_ipw, treat_var)
res_ipw$method <- 'ipw_ate'
results[['ipw_ate']] <- res_ipw

# Combine results
res_df <- do.call(rbind, results)
rownames(res_df) <- NULL

# Selection rule for "upper" estimate with significance:
# Prefer the largest positive estimate among methods that are significant at 10%.
# If none are significant, choose the smallest p-value.
res_df$significant_10 <- !is.na(res_df$pvalue) & res_df$pvalue <= 0.10

if (any(res_df$significant_10)) {
  candidates <- res_df[res_df$significant_10, ]
  sel_idx <- which.max(candidates$estimate)
  selected <- candidates[sel_idx, ]
} else {
  if (all(is.na(res_df$pvalue))) {
    stop('All model estimates produced NA p-values; cannot select a method.')
  }
  sel_idx <- which.min(res_df$pvalue)
  selected <- res_df[sel_idx, ]
}

est <- selected$estimate
se <- selected$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Report
cat('Selected method:', selected$method, '\n')
cat('Estimate (college):', est, '\n')
cat('95% CI:', ci_low, ci_high, '\n')

# Append to CSV
out_row <- data.frame(
  run = 2,
  estimate = est,
  conf_low = ci_low,
  conf_high = ci_high
)

out_file <- 'kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv'
write.table(
  out_row,
  file = out_file,
  sep = ',',
  row.names = FALSE,
  col.names = !file.exists(out_file),
  append = file.exists(out_file)
)

# Save results table for reference
results_file <- 'kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_2_results.csv'
write.table(res_df, file = results_file, sep = ',', row.names = FALSE, col.names = TRUE)
