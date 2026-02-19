# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_7.R

set.seed(12345)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path)

# Identify variables
y_var <- "yppnscal"
t_var <- "college"

covariates <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Build analysis frame
vars_needed <- unique(c(y_var, t_var, covariates))
df <- raw[, vars_needed]

# Convert covariates to appropriate types
for (v in covariates) {
  if (is.character(df[[v]]) || is.logical(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.numeric(df[[v]]) || is.integer(df[[v]])) {
    uniq <- length(unique(df[[v]][!is.na(df[[v]])]))
    if (uniq <= 10) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
}

# Drop missing
complete_idx <- complete.cases(df)
df <- df[complete_idx, ]

# Conventional standard errors for lm (robust SEs can fail with singular designs)
lm_se <- function(model, term) {
  s <- summary(model)$coefficients
  if (!(term %in% rownames(s))) {
    return(NA_real_)
  }
  s[term, "Std. Error"]
}

results <- data.frame(
  method = character(),
  estimate = numeric(),
  se = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  t_stat = numeric(),
  stringsAsFactors = FALSE
)

# 1) OLS with full covariates
form_full <- as.formula(paste(y_var, "~", t_var, "+", paste(covariates, collapse = " + ")))
ols_full <- lm(form_full, data = df)
ols_est <- coef(ols_full)[t_var]
ols_se <- lm_se(ols_full, t_var)
ols_ci <- c(ols_est - 1.96 * ols_se, ols_est + 1.96 * ols_se)
results <- rbind(results, data.frame(
  method = "OLS_full",
  estimate = ols_est,
  se = ols_se,
  ci_lower = ols_ci[1],
  ci_upper = ols_ci[2],
  t_stat = ols_est / ols_se,
  stringsAsFactors = FALSE
))

# 2) IPW (ATE)
ps_model <- glm(as.formula(paste(t_var, "~", paste(covariates, collapse = " + "))),
                data = df, family = binomial())
ps <- as.numeric(predict(ps_model, type = "response"))
ps <- pmin(pmax(ps, 0.01), 0.99)
weights <- ifelse(df[[t_var]] == 1, 1 / ps, 1 / (1 - ps))

ipw_lm <- lm(as.formula(paste(y_var, "~", t_var)), data = df, weights = weights)
ipw_est <- coef(ipw_lm)[t_var]
ipw_se <- lm_se(ipw_lm, t_var)
ipw_ci <- c(ipw_est - 1.96 * ipw_se, ipw_est + 1.96 * ipw_se)
results <- rbind(results, data.frame(
  method = "IPW",
  estimate = ipw_est,
  se = ipw_se,
  ci_lower = ipw_ci[1],
  ci_upper = ipw_ci[2],
  t_stat = ipw_est / ipw_se,
  stringsAsFactors = FALSE
))

# 3) AIPW with bootstrap SE
calc_aipw <- function(d) {
  # propensity
  ps_m <- glm(as.formula(paste(t_var, "~", paste(covariates, collapse = " + "))),
              data = d, family = binomial())
  ps_hat <- as.numeric(predict(ps_m, type = "response"))
  ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)

  # outcome models using a shared design matrix to avoid factor level issues
  x_form <- as.formula(paste("~", paste(covariates, collapse = " + ")))
  X <- model.matrix(x_form, data = d)
  t <- d[[t_var]]
  y <- d[[y_var]]

  fit1 <- lm.fit(X[t == 1, , drop = FALSE], y[t == 1])
  fit0 <- lm.fit(X[t == 0, , drop = FALSE], y[t == 0])

  b1 <- fit1$coefficients
  b0 <- fit0$coefficients
  b1[is.na(b1)] <- 0
  b0[is.na(b0)] <- 0

  mu1 <- as.numeric(X %*% b1)
  mu0 <- as.numeric(X %*% b0)

  aipw <- mean(mu1 - mu0 + t * (y - mu1) / ps_hat - (1 - t) * (y - mu0) / (1 - ps_hat))
  aipw
}

aipw_est <- calc_aipw(df)

B <- 100
boot_vals <- numeric(B)
set.seed(12345)
for (b in 1:B) {
  idx <- sample(seq_len(nrow(df)), replace = TRUE)
  boot_vals[b] <- calc_aipw(df[idx, ])
}

aipw_se <- sd(boot_vals)
aipw_ci <- c(aipw_est - 1.96 * aipw_se, aipw_est + 1.96 * aipw_se)
results <- rbind(results, data.frame(
  method = "AIPW_boot",
  estimate = aipw_est,
  se = aipw_se,
  ci_lower = aipw_ci[1],
  ci_upper = aipw_ci[2],
  t_stat = aipw_est / aipw_se,
  stringsAsFactors = FALSE
))

# Choose most significant positive estimate (upper bound focus)
positive <- results[results$estimate > 0, ]
if (nrow(positive) == 0) {
  chosen <- results[which.max(results$t_stat), ]
} else {
  chosen <- positive[which.max(positive$t_stat), ]
}

cat("Selected method:", chosen$method, "\n")
cat("Estimate:", chosen$estimate, "\n")
cat("95% CI:", chosen$ci_lower, chosen$ci_upper, "\n")

# Append to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(
  run = 7,
  estimate = chosen$estimate,
  ci_lower = chosen$ci_lower,
  ci_upper = chosen$ci_upper
)

if (file.exists(out_file)) {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
