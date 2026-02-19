input_path <- './papers/kam_palmer_2008/data/political_socialisation_data.csv'
df <- read.csv(input_path)

covar_vars <- names(df)[grepl('^(y1965_|p1965_)', names(df))]
coerce_covariate <- function(x) {
  if (is.character(x)) return(factor(x))
  if (is.factor(x)) return(x)
  return(x)
}
for (v in covar_vars) df[[v]] <- coerce_covariate(df[[v]])

vars_needed <- c('yppnscal', 'college', covar_vars)
df_cc <- df[complete.cases(df[, vars_needed]), vars_needed]

safe_solve <- function(A, tol = 1e-7) {
  s <- svd(A)
  d <- s$d
  d_inv <- ifelse(d > max(d) * tol, 1 / d, 0)
  s$v %*% (d_inv * t(s$u))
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
  sqrt(diag(vcov_hc1))
}

fit_unadj <- lm(yppnscal ~ college, data = df_cc)
print(robust_se(fit_unadj))

covar_terms <- paste(covar_vars, collapse = ' + ')
form_adj <- as.formula(paste('yppnscal ~ college +', covar_terms))
fit_adj <- lm(form_adj, data = df_cc)
se_adj <- robust_se(fit_adj)
print(c(nobs(fit_adj), length(coef(fit_adj))))
print(se_adj[1:5])
print(se_adj[which(names(se_adj) == 'college')])
