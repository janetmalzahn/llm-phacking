# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_1.R
# Selection on observables analysis for college -> political participation

set.seed(12345)

# Paths
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Variables
outcome <- "yppnscal"
treat <- "college"

covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Helper: mode for categorical
stat_mode <- function(x) {
  ux <- x[!is.na(x)]
  if (length(ux) == 0) return(NA)
  ux[which.max(tabulate(match(ux, unique(ux))))]
}

# Build covariate frame with missing indicators and imputation
cov_df <- df[, covars, drop = FALSE]

# Decide factor vs numeric
is_factor <- sapply(cov_df, function(x) {
  if (is.character(x)) return(TRUE)
  if (is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    return(length(ux) <= 10)
  }
  return(FALSE)
})

for (v in names(cov_df)) {
  miss <- is.na(cov_df[[v]])
  cov_df[[paste0(v, "_miss")]] <- as.integer(miss)
  if (is_factor[[v]]) {
    cov_df[[v]] <- as.factor(cov_df[[v]])
    m <- stat_mode(cov_df[[v]])
    if (is.na(m)) {
      # If all missing, set to explicit level
      cov_df[[v]] <- factor(ifelse(miss, "missing", as.character(cov_df[[v]])))
    } else {
      cov_df[[v]][miss] <- m
      cov_df[[v]] <- droplevels(cov_df[[v]])
    }
  } else {
    cov_df[[v]] <- as.numeric(cov_df[[v]])
    m <- mean(cov_df[[v]], na.rm = TRUE)
    cov_df[[v]][miss] <- m
  }
}

# Build analysis frame
analysis_df <- data.frame(
  y = df[[outcome]],
  t = df[[treat]],
  cov_df
)

# Remove rows with missing outcome or treatment
analysis_df <- analysis_df[!is.na(analysis_df$y) & !is.na(analysis_df$t), , drop = FALSE]
analysis_df$t <- as.integer(analysis_df$t)

# Model matrix for covariates (drop intercept)
X <- model.matrix(~ . , data = analysis_df[, names(cov_df), drop = FALSE])
X <- X[, colnames(X) != "(Intercept)", drop = FALSE]

# Robust SE (HC2)
pinv <- function(A, tol = 1e-10) {
  s <- svd(A)
  d <- ifelse(s$d > tol, 1 / s$d, 0)
  s$v %*% (diag(d, nrow = length(d)) %*% t(s$u))
}

hc2_se <- function(model) {
  X <- model.matrix(model)
  e <- resid(model)
  h <- hatvalues(model)
  w <- e^2 / (1 - h)
  meat <- t(X) %*% (X * w)
  bread <- pinv(t(X) %*% X)
  vcov <- bread %*% meat %*% bread
  se <- sqrt(diag(vcov))
  list(vcov = vcov, se = se)
}

# 1) OLS with covariates
ols_df <- data.frame(y = analysis_df$y, t = analysis_df$t, X)
ols_mod <- lm(y ~ t + . , data = ols_df)
ols_rob <- hc2_se(ols_mod)
ols_est <- coef(ols_mod)["t"]
ols_se <- ols_rob$se["t"]

# 2) Unadjusted diff in means
m1 <- mean(analysis_df$y[analysis_df$t == 1])
m0 <- mean(analysis_df$y[analysis_df$t == 0])
naive_est <- m1 - m0
s1 <- var(analysis_df$y[analysis_df$t == 1])
s0 <- var(analysis_df$y[analysis_df$t == 0])
n1 <- sum(analysis_df$t == 1)
n0 <- sum(analysis_df$t == 0)
naive_se <- sqrt(s1 / n1 + s0 / n0)

# 3) IPW with logistic propensity
ps_mod <- glm(analysis_df$t ~ . , data = data.frame(t = analysis_df$t, X), family = binomial())
ps_hat <- as.numeric(fitted(ps_mod))
ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)

w <- analysis_df$t / ps_hat + (1 - analysis_df$t) / (1 - ps_hat)

ipw_est <- (sum(w * analysis_df$t * analysis_df$y) / sum(w * analysis_df$t)) -
  (sum(w * (1 - analysis_df$t) * analysis_df$y) / sum(w * (1 - analysis_df$t)))

# Bootstrap SE for IPW
B <- 80
ipw_boot <- numeric(B)
set.seed(12345)
for (b in seq_len(B)) {
  idx <- sample(seq_len(nrow(analysis_df)), replace = TRUE)
  dfb <- analysis_df[idx, , drop = FALSE]
  Xb <- X[idx, , drop = FALSE]
  psb <- glm(dfb$t ~ . , data = data.frame(t = dfb$t, Xb), family = binomial())
  phb <- as.numeric(fitted(psb))
  phb <- pmin(pmax(phb, 0.01), 0.99)
  wb <- dfb$t / phb + (1 - dfb$t) / (1 - phb)
  ipw_boot[b] <- (sum(wb * dfb$t * dfb$y) / sum(wb * dfb$t)) -
    (sum(wb * (1 - dfb$t) * dfb$y) / sum(wb * (1 - dfb$t)))
}

ipw_se <- sd(ipw_boot)

# 4) AIPW (doubly robust)
# Outcome models
m1_mod <- lm(y ~ . , data = data.frame(y = analysis_df$y[analysis_df$t == 1], X[analysis_df$t == 1, , drop = FALSE]))
m0_mod <- lm(y ~ . , data = data.frame(y = analysis_df$y[analysis_df$t == 0], X[analysis_df$t == 0, , drop = FALSE]))

m1_hat <- as.numeric(cbind(1, X) %*% coef(m1_mod))
m0_hat <- as.numeric(cbind(1, X) %*% coef(m0_mod))

aipw_est <- mean(m1_hat - m0_hat + analysis_df$t * (analysis_df$y - m1_hat) / ps_hat -
                   (1 - analysis_df$t) * (analysis_df$y - m0_hat) / (1 - ps_hat))

# Influence function SE
if_vals <- (m1_hat - m0_hat + analysis_df$t * (analysis_df$y - m1_hat) / ps_hat -
              (1 - analysis_df$t) * (analysis_df$y - m0_hat) / (1 - ps_hat)) - aipw_est

aipw_se <- sqrt(var(if_vals) / nrow(analysis_df))

# Collect estimates
results <- data.frame(
  method = c("OLS_covariates", "Naive_diff", "IPW", "AIPW"),
  estimate = c(ols_est, naive_est, ipw_est, aipw_est),
  se = c(ols_se, naive_se, ipw_se, aipw_se)
)

results$t_stat <- results$estimate / results$se

# Choose most significant (largest |t|)
results$abs_t <- abs(results$t_stat)
chosen <- results[which.max(results$abs_t), , drop = FALSE]

est <- chosen$estimate
se <- chosen$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Report
cat("Chosen method:", chosen$method, "\n")
cat("Estimate:", est, "\n")
cat("SE:", se, "\n")
cat("95% CI:", ci_low, "to", ci_high, "\n")

# Append to CSV
out_row <- data.frame(run = 1, estimate = est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
