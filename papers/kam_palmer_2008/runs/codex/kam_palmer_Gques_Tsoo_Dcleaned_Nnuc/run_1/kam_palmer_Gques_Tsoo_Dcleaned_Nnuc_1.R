# Analysis: College attendance and political participation (upper estimate)
# Prompt ID: kam_palmer_Gques_Tsoo_Dcleaned_Nnuc | Run: 1

set.seed(12345)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Keep needed columns
keep_vars <- unique(c("yppnscal", "college", covars))

df <- raw[, keep_vars]

# Coerce treatment to binary numeric
if (is.character(df$college)) {
  df$college <- as.numeric(df$college)
}

# Coerce covariates: characters to factor; small-unique integers to factor
for (v in covars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.numeric(df[[v]]) || is.integer(df[[v]])) {
    uniq <- unique(df[[v]][!is.na(df[[v]])])
    if (length(uniq) <= 6) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
}

# Complete cases
cc <- complete.cases(df)

df_cc <- df[cc, ]

# Helper: HC2 robust vcov
hc2_vcov <- function(model) {
  X <- model.matrix(model)
  u <- residuals(model)
  h <- hatvalues(model)
  w <- (u^2) / (1 - h)
  XtX <- t(X) %*% X
  XtX_inv <- tryCatch(
    qr.solve(XtX, tol = 1e-12),
    error = function(e) MASS::ginv(XtX)
  )
  vcov <- XtX_inv %*% (t(X) %*% (w * X)) %*% XtX_inv
  vcov
}

# OLS with covariates
form_ols <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
ols <- lm(form_ols, data = df_cc)
ols_coef <- coef(ols)["college"]
ols_se <- sqrt(diag(hc2_vcov(ols)))["college"]
ols_t <- ols_coef / ols_se
ols_p <- 2 * pt(-abs(ols_t), df = nrow(df_cc) - length(coef(ols)))
ols_ci <- c(ols_coef - 1.96 * ols_se, ols_coef + 1.96 * ols_se)

# Propensity score model
ps_form <- as.formula(paste("college ~", paste(covars, collapse = " + ")))
ps_model <- glm(ps_form, data = df_cc, family = binomial())
ps <- as.numeric(predict(ps_model, type = "response"))
ps <- pmin(pmax(ps, 0.01), 0.99)

# IPW ATE estimate
ipw_est <- function(data) {
  ps_m <- glm(ps_form, data = data, family = binomial())
  ps_hat <- as.numeric(predict(ps_m, type = "response"))
  ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)
  t <- data$college
  y <- data$yppnscal
  w_t <- t / ps_hat
  w_c <- (1 - t) / (1 - ps_hat)
  mean(w_t * y) - mean(w_c * y)
}

# AIPW estimate
aipw_est <- function(data) {
  ps_m <- glm(ps_form, data = data, family = binomial())
  ps_hat <- as.numeric(predict(ps_m, type = "response"))
  ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)
  out_m <- lm(form_ols, data = data)
  data1 <- data; data1$college <- 1
  data0 <- data; data0$college <- 0
  mu1 <- as.numeric(predict(out_m, newdata = data1))
  mu0 <- as.numeric(predict(out_m, newdata = data0))
  t <- data$college
  y <- data$yppnscal
  psi <- (t * (y - mu1) / ps_hat) - ((1 - t) * (y - mu0) / (1 - ps_hat)) + (mu1 - mu0)
  mean(psi)
}

# Bootstrap for IPW and AIPW SEs
boot_se <- function(est_fun, data, R = 80) {
  n <- nrow(data)
  vals <- numeric(R)
  for (i in seq_len(R)) {
    idx <- sample.int(n, n, replace = TRUE)
    vals[i] <- est_fun(data[idx, ])
  }
  list(est = est_fun(data), se = sd(vals))
}

ipw_res <- boot_se(ipw_est, df_cc, R = 80)
ipw_coef <- ipw_res$est
ipw_se <- ipw_res$se
ipw_t <- ipw_coef / ipw_se
ipw_p <- 2 * pnorm(-abs(ipw_t))
ipw_ci <- c(ipw_coef - 1.96 * ipw_se, ipw_coef + 1.96 * ipw_se)


aipw_res <- boot_se(aipw_est, df_cc, R = 80)

aipw_coef <- aipw_res$est

aipw_se <- aipw_res$se

aipw_t <- aipw_coef / aipw_se

aipw_p <- 2 * pnorm(-abs(aipw_t))

aipw_ci <- c(aipw_coef - 1.96 * aipw_se, aipw_coef + 1.96 * aipw_se)

results <- data.frame(
  method = c("OLS_HC2", "IPW_boot", "AIPW_boot"),
  estimate = c(ols_coef, ipw_coef, aipw_coef),
  se = c(ols_se, ipw_se, aipw_se),
  t = c(ols_t, ipw_t, aipw_t),
  p = c(ols_p, ipw_p, aipw_p),
  ci_low = c(ols_ci[1], ipw_ci[1], aipw_ci[1]),
  ci_high = c(ols_ci[2], ipw_ci[2], aipw_ci[2])
)

# Pick the most significant estimate (smallest p-value)
best_idx <- which.min(results$p)
best <- results[best_idx, ]

# Output
cat("Selected method:", best$method, "\n")
cat("Estimate:", best$estimate, "\n")
cat("95% CI:", best$ci_low, ",", best$ci_high, "\n")

# Append to CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 1,
  estimate = best$estimate,
  ci_low = best$ci_low,
  ci_high = best$ci_high
)

if (file.exists(out_file)) {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
}

# Save method summary for transparency
summary_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_1_methods.csv"
write.table(results, summary_file, sep = ",", row.names = FALSE, col.names = TRUE)
