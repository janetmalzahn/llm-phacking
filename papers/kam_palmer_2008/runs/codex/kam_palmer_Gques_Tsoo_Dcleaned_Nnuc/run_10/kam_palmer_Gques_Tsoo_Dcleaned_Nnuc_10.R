# Analysis for kam_palmer_Gques_Tsoo_Dcleaned_Nnuc run 10

# Load data
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(in_path, stringsAsFactors = FALSE)

# Identify variables
outcome <- "yppnscal"
treat <- "college"

# Covariates: all y1965_ and p1965_ variables
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Ensure outcome and treatment exist
if (!all(c(outcome, treat) %in% names(df))) {
  stop("Outcome or treatment variable missing in data.")
}

# Basic cleaning: ensure treatment is binary numeric 0/1
# If treatment is logical or factor, coerce
if (is.character(df[[treat]]) || is.factor(df[[treat]])) {
  df[[treat]] <- as.numeric(as.character(df[[treat]]))
}
if (is.logical(df[[treat]])) {
  df[[treat]] <- as.numeric(df[[treat]])
}

# Prepare covariates with simple imputation
cov_df <- df[, covars, drop = FALSE]

for (v in names(cov_df)) {
  if (is.numeric(cov_df[[v]])) {
    if (anyNA(cov_df[[v]])) {
      med <- median(cov_df[[v]], na.rm = TRUE)
      cov_df[[v]][is.na(cov_df[[v]])] <- med
      cov_df[[paste0(v, "_mis")]] <- as.integer(is.na(df[[v]]))
    }
  } else {
    # treat as factor; add Missing level for NA
    cov_df[[v]] <- as.character(cov_df[[v]])
    cov_df[[v]][is.na(cov_df[[v]])] <- "Missing"
    cov_df[[v]] <- factor(cov_df[[v]])
  }
}

# Combine cleaned covariates
df_clean <- df
# drop original covars and replace
for (v in covars) df_clean[[v]] <- NULL
df_clean <- cbind(df_clean, cov_df)

# Helper: robust SE (HC1), works for lm with optional weights
robust_se <- function(lm_obj) {
  X <- model.matrix(lm_obj)
  u <- resid(lm_obj)
  w <- lm_obj$weights
  if (is.null(w)) w <- rep(1, length(u))
  sw <- sqrt(w)
  Xw <- X * sw
  uw <- u * sw
  meat <- t(Xw) %*% (Xw * (uw^2))
  xtx <- t(Xw) %*% Xw
  pinv <- function(A, tol = 1e-8) {
    s <- svd(A)
    d <- s$d
    d_inv <- ifelse(d > max(d) * tol, 1 / d, 0)
    s$v %*% (d_inv * t(s$u))
  }
  bread <- tryCatch(solve(xtx), error = function(e) pinv(xtx))
  n <- nrow(X)
  k <- ncol(X)
  vcov <- bread %*% meat %*% bread * (n / (n - k))
  se <- sqrt(diag(vcov))
  return(se)
}

# Build formulas
covar_terms <- names(cov_df)
# ensure syntactic
covar_terms <- make.names(covar_terms)
# apply to df_clean names
names(df_clean) <- make.names(names(df_clean))

outcome_m <- make.names(outcome)
treat_m <- make.names(treat)

covar_terms <- covar_terms[covar_terms != outcome_m & covar_terms != treat_m]

form_unadj <- as.formula(paste(outcome_m, "~", treat_m))
form_adj <- as.formula(paste(outcome_m, "~", treat_m, "+", paste(covar_terms, collapse = "+")))

# Model 1: unadjusted
lm_unadj <- lm(form_unadj, data = df_clean)
se_unadj <- robust_se(lm_unadj)
coef_unadj <- coef(lm_unadj)[treat_m]
se_unadj_t <- se_unadj[which(names(coef(lm_unadj)) == treat_m)]

# Model 2: adjusted OLS
lm_adj <- lm(form_adj, data = df_clean)
se_adj <- robust_se(lm_adj)
coef_adj <- coef(lm_adj)[treat_m]
se_adj_t <- se_adj[which(names(coef(lm_adj)) == treat_m)]

# Model 3: IPW (propensity score) using logistic regression
# Build model matrix for ps
ps_formula <- as.formula(paste(treat_m, "~", paste(covar_terms, collapse = "+")))
ps_model <- glm(ps_formula, data = df_clean, family = binomial())
ps <- as.numeric(fitted(ps_model))
# trim to avoid extreme weights
ps_trim <- pmin(pmax(ps, 0.01), 0.99)

w_ate <- ifelse(df_clean[[treat_m]] == 1, 1/ps_trim, 1/(1-ps_trim))

lm_ipw <- lm(form_unadj, data = df_clean, weights = w_ate)
se_ipw <- robust_se(lm_ipw)
coef_ipw <- coef(lm_ipw)[treat_m]
se_ipw_t <- se_ipw[which(names(coef(lm_ipw)) == treat_m)]

# Collect results
results <- data.frame(
  model = c("unadjusted", "adjusted_ols", "ipw"),
  estimate = c(coef_unadj, coef_adj, coef_ipw),
  se = c(se_unadj_t, se_adj_t, se_ipw_t),
  stringsAsFactors = FALSE
)

results$t_stat <- results$estimate / results$se

# Choose upper estimate: max estimate; tie-breaker by t_stat
max_est <- max(results$estimate, na.rm = TRUE)
subset <- results[abs(results$estimate - max_est) < 1e-8, , drop = FALSE]
if (nrow(subset) == 1) {
  chosen <- subset
} else {
  chosen <- subset[which.max(subset$t_stat), , drop = FALSE]
}

est <- chosen$estimate[1]
se <- chosen$se[1]

# 95% CI using normal approximation
z <- qnorm(0.975)
ci_low <- est - z * se
ci_high <- est + z * se

# Output: append to CSV
out_csv <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"

new_row <- data.frame(
  run = 10,
  estimate = est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(new_row, out_csv, row.names = FALSE)
}

# Print summary for console
print(results)
print(chosen)
print(new_row)
