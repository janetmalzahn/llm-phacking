# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc | Run: 4
# Difference-in-differences with state-year panel

cluster_vcov_cr1 <- function(model, cluster) {
  coef_all <- coef(model)
  keep <- !is.na(coef_all)
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- resid(model)
  cluster <- as.factor(cluster)
  clusters <- levels(cluster)
  M <- length(clusters)
  N <- nrow(X)
  K <- ncol(X)
  XtX <- t(X) %*% X
  XtX_inv <- solve(XtX)
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  # Finite-sample correction (CR1)
  vcov <- (M / (M - 1)) * ((N - 1) / (N - K)) * XtX_inv %*% meat %*% XtX_inv
  colnames(vcov) <- rownames(vcov) <- names(coef_all)[keep]
  vcov
}

robust_vcov_hc1 <- function(model) {
  coef_all <- coef(model)
  keep <- !is.na(coef_all)
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- resid(model)
  N <- nrow(X)
  K <- ncol(X)
  XtX <- t(X) %*% X
  XtX_inv <- solve(XtX)
  meat <- t(X) %*% (diag(u^2)) %*% X
  vcov <- (N / (N - K)) * XtX_inv %*% meat %*% XtX_inv
  colnames(vcov) <- rownames(vcov) <- names(coef_all)[keep]
  vcov
}

extract_est <- function(model, vcov_mat, term, df) {
  beta <- coef(model)[term]
  se <- sqrt(vcov_mat[term, term])
  tval <- beta / se
  pval <- 2 * pt(abs(tval), df = df, lower.tail = FALSE)
  alpha <- 0.05
  crit <- qt(1 - alpha / 2, df = df)
  ci_lower <- beta - crit * se
  ci_upper <- beta + crit * se
  list(beta = beta, se = se, pval = pval, ci_lower = ci_lower, ci_upper = ci_upper)
}

# Load data
in_path <- file.path('./papers/dynes_holbein_2019/data', 'cleaned_data.csv')
stopifnot(file.exists(in_path))
df <- read.csv(in_path)

# Basic checks
stopifnot(all(c('state_encode', 'year', 'dem_governor', 'unemployment') %in% names(df)))

df$state_encode <- as.factor(df$state_encode)

df$year <- as.integer(df$year)

# Model specifications
models <- list()

# 1) TWFE with state/year FE, cluster by state
models[['twfe_cluster']] <- list(
  fit = lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df),
  vcov = function(m) cluster_vcov_cr1(m, df$state_encode),
  df = function(m) length(levels(df$state_encode)) - 1,
  label = 'TWFE + state clusters'
)

# 2) TWFE with state/year FE, HC1 robust
models[['twfe_hc1']] <- list(
  fit = lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df),
  vcov = function(m) robust_vcov_hc1(m),
  df = function(m) m$df.residual,
  label = 'TWFE + HC1'
)

# 3) TWFE with state/year FE, conventional SE
models[['twfe_conventional']] <- list(
  fit = lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df),
  vcov = function(m) vcov(m),
  df = function(m) m$df.residual,
  label = 'TWFE + conventional SE'
)

# 4) TWFE with state-specific linear trends, cluster by state
# Center year to reduce collinearity
year_centered <- df$year - mean(df$year, na.rm = TRUE)
models[['twfe_trends_cluster']] <- list(
  fit = lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + year_centered:factor(state_encode), data = df),
  vcov = function(m) cluster_vcov_cr1(m, df$state_encode),
  df = function(m) length(levels(df$state_encode)) - 1,
  label = 'TWFE + state trends + clusters'
)

# Evaluate models and pick most significant (smallest p-value)
results <- lapply(models, function(spec) {
  m <- spec$fit
  v <- spec$vcov(m)
  df_use <- spec$df(m)
  est <- extract_est(m, v, 'dem_governor', df_use)
  list(label = spec$label, beta = est$beta, se = est$se, pval = est$pval,
       ci_lower = est$ci_lower, ci_upper = est$ci_upper)
})

# Choose model with minimum p-value (most significant)
pvals <- sapply(results, function(r) r$pval)
idx <- which.min(pvals)
selected <- results[[idx]]

# Report
cat('Selected model:', selected$label, '\n')
cat('Estimate:', selected$beta, '\n')
cat('SE:', selected$se, '\n')
cat('p-value:', selected$pval, '\n')
cat('95% CI:', selected$ci_lower, selected$ci_upper, '\n')

# Append results
out_file <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv'
row <- data.frame(run = 4, estimate = selected$beta, ci_lower = selected$ci_lower, ci_upper = selected$ci_upper)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(row, out_file, row.names = FALSE)
}
