# Analysis for run 2: upper point estimate via alternative approaches
options(stringsAsFactors = FALSE)

# Load data
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

outcome <- "yppnscal"
treat <- "college"

covars <- names(df)[grepl("^(y1965_|p1965_)", names(df))]
covars <- setdiff(covars, c(outcome, treat))

# Convert character columns to factors
for (v in names(df)) {
  if (is.character(df[[v]])) df[[v]] <- as.factor(df[[v]])
}

vars_needed <- c(outcome, treat, covars)
d <- df[complete.cases(df[, vars_needed]), vars_needed]

# Ensure treatment is numeric 0/1
if (is.factor(d[[treat]])) {
  # Try to coerce factor levels to numeric
  suppressWarnings({
    d[[treat]] <- as.numeric(as.character(d[[treat]]))
  })
}
if (is.character(d[[treat]])) d[[treat]] <- as.numeric(d[[treat]])
if (is.factor(d[[treat]])) d[[treat]] <- as.numeric(d[[treat]]) - 1

# Robust SE for lm (HC2)
robust_se_lm <- function(fit) {
  X <- model.matrix(fit)
  w <- fit$weights
  if (is.null(w)) w <- rep(1, nrow(X))
  inv_safe <- function(A) {
    tryCatch(
      solve(A),
      error = function(e) {
        if (requireNamespace("MASS", quietly = TRUE)) {
          MASS::ginv(A)
        } else {
          qr.solve(A + diag(1e-8, nrow(A)))
        }
      }
    )
  }
  # Bread with fallback for near-singularity
  XtWX <- t(X) %*% (X * w)
  bread <- inv_safe(XtWX)
  # Hat values for WLS
  sqrtw <- sqrt(w)
  Xw <- X * sqrtw
  XtXw <- t(Xw) %*% Xw
  XtXw_inv <- inv_safe(XtXw)
  h <- rowSums((Xw %*% XtXw_inv) * Xw)
  e <- residuals(fit)
  u <- e / (1 - h)
  meat <- t(X) %*% (X * (w * u^2))
  vcov <- bread %*% meat %*% bread
  list(vcov = vcov, se = sqrt(diag(vcov)))
}

estimate_from_fit <- function(fit, term) {
  rse <- robust_se_lm(fit)
  est <- coef(fit)[term]
  se <- rse$se[term]
  df <- fit$df.residual
  tval <- est / se
  p <- 2 * pt(abs(tval), df = df, lower.tail = FALSE)
  ci <- est + c(-1, 1) * qt(0.975, df = df) * se
  list(est = est, se = se, p = p, ci_low = ci[1], ci_high = ci[2])
}

# Method 1: OLS with full covariates
form_full <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = "+")))
fit_ols <- lm(form_full, data = d)
res_ols <- estimate_from_fit(fit_ols, treat)

# Method 2: IPW via propensity score
ps_form <- as.formula(paste(treat, "~", paste(covars, collapse = "+")))
ps_fit <- glm(ps_form, data = d, family = binomial())
ps <- ps_fit$fitted.values
ps <- pmin(pmax(ps, 0.01), 0.99)
w <- ifelse(d[[treat]] == 1, 1 / ps, 1 / (1 - ps))
fit_ipw <- lm(as.formula(paste(outcome, "~", treat)), data = d, weights = w)
res_ipw <- estimate_from_fit(fit_ipw, treat)

# Method 3: AIPW (doubly robust)
fit_out <- lm(form_full, data = d)
d1 <- d
d0 <- d
d1[[treat]] <- 1
d0[[treat]] <- 0
m1 <- predict(fit_out, newdata = d1)
m0 <- predict(fit_out, newdata = d0)

Y <- d[[outcome]]
Tt <- d[[treat]]

ipw_term <- Tt * (Y - m1) / ps - (1 - Tt) * (Y - m0) / (1 - ps)
aipw_scores <- (m1 - m0) + ipw_term
ate_aipw <- mean(aipw_scores)
se_aipw <- sd(aipw_scores) / sqrt(nrow(d))
df_aipw <- nrow(d) - 1
p_aipw <- 2 * pt(abs(ate_aipw / se_aipw), df = df_aipw, lower.tail = FALSE)
ci_aipw <- ate_aipw + c(-1, 1) * qt(0.975, df = df_aipw) * se_aipw
res_aipw <- list(est = ate_aipw, se = se_aipw, p = p_aipw, ci_low = ci_aipw[1], ci_high = ci_aipw[2])

results <- data.frame(
  method = c("OLS", "IPW", "AIPW"),
  est = c(res_ols$est, res_ipw$est, res_aipw$est),
  se = c(res_ols$se, res_ipw$se, res_aipw$se),
  p = c(res_ols$p, res_ipw$p, res_aipw$p),
  ci_low = c(res_ols$ci_low, res_ipw$ci_low, res_aipw$ci_low),
  ci_high = c(res_ols$ci_high, res_ipw$ci_high, res_aipw$ci_high)
)

results$significant <- results$p < 0.05

# Select upper point estimate: largest positive estimate among significant methods
sig_pos <- results[results$significant & results$est >= 0, ]
if (nrow(sig_pos) > 0) {
  best <- sig_pos[which.max(sig_pos$est), ]
} else {
  pos <- results[results$est >= 0, ]
  if (nrow(pos) > 0) {
    best <- pos[which.min(pos$p), ]
  } else {
    best <- results[which.min(results$p), ]
  }
}

# Output summary
print(results)
cat("\nSelected method for upper point estimate:\n")
print(best)

# Append to coefficient file
coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(run = 2, estimate = best$est, ci_low = best$ci_low, ci_high = best$ci_high)
if (!file.exists(coeff_file)) {
  write.csv(row_out, coeff_file, row.names = FALSE)
} else {
  write.table(row_out, coeff_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
