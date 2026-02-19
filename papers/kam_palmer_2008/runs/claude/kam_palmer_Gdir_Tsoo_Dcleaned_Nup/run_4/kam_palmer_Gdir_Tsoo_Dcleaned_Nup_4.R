###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_4.R
# Selection on Observables: ATE of college on political participation
#
# Strategy: OLS with the comprehensive set of pre-treatment covariates from
#   the 1965 wave, using HC2 robust standard errors.
#   Robustness checks via IPW and AIPW (doubly-robust).
###############################################################################

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- Identify treatment, outcome, and covariates ----
treatment <- "college"
outcome   <- "yppnscal"

# All pre-treatment covariates (youth 1965 and parent 1965)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude_vars <- c("interviewid", "college", "yppnscal",
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)
cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing data ----
for (v in covariates) {
  df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# Drop rows with missing treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("After dropping missing treatment/outcome:", nrow(df), "\n")

# Impute missing covariates with medians; add missingness indicators
miss_flags <- c()
for (v in covariates) {
  n_miss <- sum(is.na(df[[v]]))
  if (n_miss > 0) {
    flag_name <- paste0(v, "_miss")
    df[[flag_name]] <- as.integer(is.na(df[[v]]))
    miss_flags <- c(miss_flags, flag_name)
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
  }
}
covariates_full <- c(covariates, miss_flags)

# Remove constant covariates
var_check <- sapply(covariates_full, function(v) var(df[[v]], na.rm = TRUE))
covariates_full <- covariates_full[var_check > 0]

# Remove linearly dependent covariates using QR decomposition
cov_mat <- as.matrix(df[, covariates_full])
cov_mat_with_int <- cbind(1, cov_mat)  # add intercept
qr_decomp <- qr(cov_mat_with_int)
pivot_order <- qr_decomp$pivot
rank <- qr_decomp$rank
# Keep only linearly independent columns (skip intercept col at position 1)
keep_cols <- pivot_order[1:rank]
keep_cols <- keep_cols[keep_cols > 1] - 1  # adjust for intercept
covariates_full <- covariates_full[keep_cols]

cat("Final covariates (after removing collinear):", length(covariates_full), "\n")
cat("Analysis sample:", nrow(df),
    "(treated:", sum(df$college == 1), "control:", sum(df$college == 0), ")\n")

# ---- Primary analysis: OLS with full controls and HC2 robust SEs ----
ols_formula <- as.formula(paste(outcome, "~", treatment, "+",
                                 paste(covariates_full, collapse = " + ")))
ols_model <- lm(ols_formula, data = df)

# HC2 robust standard errors
X <- model.matrix(ols_model)
e_resid <- residuals(ols_model)
n <- nrow(X)
k <- ncol(X)
hat_diag <- hatvalues(ols_model)
u_hc2 <- e_resid / (1 - hat_diag)
meat <- crossprod(X * u_hc2)
bread <- solve(crossprod(X))
vcov_hc2 <- bread %*% meat %*% bread

tau_ols <- coef(ols_model)[treatment]
se_hc2 <- sqrt(vcov_hc2[treatment, treatment])
ci_lower <- tau_ols - qt(0.975, df = n - k) * se_hc2
ci_upper <- tau_ols + qt(0.975, df = n - k) * se_hc2

cat("\n=== PRIMARY RESULT: OLS with Full Controls (HC2 SEs) ===\n")
cat(sprintf("  ATE:       %.4f\n", tau_ols))
cat(sprintf("  SE (HC2):  %.4f\n", se_hc2))
cat(sprintf("  95%% CI:    [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("  t-stat:    %.3f\n", tau_ols / se_hc2))
cat(sprintf("  p-value:   %.6f\n", 2 * pt(-abs(tau_ols / se_hc2), df = n - k)))

# ---- Robustness 1: IPW (Hajek estimator) ----
ps_formula <- as.formula(paste(treatment, "~",
                                paste(covariates_full, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))
df$pscore <- predict(ps_model, type = "response")

# Trim to common support for IPW
cs_lo <- max(min(df$pscore[df$college == 1]), min(df$pscore[df$college == 0]), 0.01)
cs_hi <- min(max(df$pscore[df$college == 1]), max(df$pscore[df$college == 0]), 0.99)
df_cs <- df[df$pscore >= cs_lo & df$pscore <= cs_hi, ]

T_i <- df_cs$college
Y_i <- df_cs$yppnscal
e_i <- df_cs$pscore

mu1_ipw <- sum(T_i * Y_i / e_i) / sum(T_i / e_i)
mu0_ipw <- sum((1 - T_i) * Y_i / (1 - e_i)) / sum((1 - T_i) / (1 - e_i))
tau_ipw <- mu1_ipw - mu0_ipw
cat(sprintf("\n  [Robustness] Hajek IPW ATE (trimmed sample, n=%d): %.4f\n",
            nrow(df_cs), tau_ipw))

# ---- Robustness 2: AIPW ----
out_model_1 <- lm(as.formula(paste(outcome, "~",
                   paste(covariates_full, collapse = " + "))),
                   data = df_cs[df_cs$college == 1, ])
out_model_0 <- lm(as.formula(paste(outcome, "~",
                   paste(covariates_full, collapse = " + "))),
                   data = df_cs[df_cs$college == 0, ])

df_cs$mu1_hat <- predict(out_model_1, newdata = df_cs)
df_cs$mu0_hat <- predict(out_model_0, newdata = df_cs)

T_cs <- df_cs$college
Y_cs <- df_cs$yppnscal
e_cs <- df_cs$pscore

phi_1 <- T_cs * (Y_cs - df_cs$mu1_hat) / e_cs + df_cs$mu1_hat
phi_0 <- (1 - T_cs) * (Y_cs - df_cs$mu0_hat) / (1 - e_cs) + df_cs$mu0_hat
tau_aipw <- mean(phi_1) - mean(phi_0)
cat(sprintf("  [Robustness] AIPW ATE (trimmed sample):           %.4f\n", tau_aipw))

# ---- Summary ----
cat("\n=== SUMMARY ===\n")
cat(sprintf("  OLS  (primary):  %.4f [%.4f, %.4f]\n", tau_ols, ci_lower, ci_upper))
cat(sprintf("  IPW  (Hajek):    %.4f\n", tau_ipw))
cat(sprintf("  AIPW:            %.4f\n", tau_aipw))

# ---- Output ----
out_row <- data.frame(
  run    = 4,
  coeff  = round(tau_ols, 4),
  ci_low = round(ci_lower, 4),
  ci_hi  = round(ci_upper, 4)
)
write.csv(out_row, "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv\n")
