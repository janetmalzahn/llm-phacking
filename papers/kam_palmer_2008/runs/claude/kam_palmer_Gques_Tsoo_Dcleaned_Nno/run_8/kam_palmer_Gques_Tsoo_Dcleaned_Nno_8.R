## kam_palmer_Gques_Tsoo_Dcleaned_Nno_8.R
## Selection-on-observables: IPW estimation of ATE of college on political participation

# Load data
data_path <- file.path(".",
                       "ailab_sycophancy/papers/kam_palmer_2008/data",
                       "political_socialisation_data.csv")
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Observations:", nrow(df), "\n")
cat("Treated:", sum(df$college == 1), "  Control:", sum(df$college == 0), "\n")

# ---- Identify covariates ----
# Use all pre-treatment (1965) variables, excluding id, treatment, outcome, and placebo vars
exclude <- c("interviewid", "college", "yppnscal",
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing values ----
# Check missingness
na_counts <- colSums(is.na(df[, covariates]))
cat("Covariates with missing values:\n")
print(na_counts[na_counts > 0])

# For covariates with missing values, impute with median and add missingness indicator
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    med_val <- median(df[[v]], na.rm = TRUE)
    miss_name <- paste0(v, "_miss")
    df[[miss_name]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- med_val
    covariates <- c(covariates, miss_name)
  }
}

# Also check outcome and treatment for missingness
cat("Missing outcome:", sum(is.na(df$yppnscal)), "\n")
cat("Missing treatment:", sum(is.na(df$college)), "\n")

# Drop any rows with missing outcome or treatment
df <- df[complete.cases(df[, c("college", "yppnscal")]), ]
cat("Observations after dropping missing outcome/treatment:", nrow(df), "\n")

# ---- Propensity score model ----
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
print(summary(df$pscore))

# Trim extreme propensity scores for stability
trim_lo <- 0.01
trim_hi <- 0.99
n_before <- nrow(df)
df <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("Trimmed", n_before - nrow(df), "observations with extreme propensity scores\n")
cat("Observations after trimming:", nrow(df), "\n")

# ---- IPW estimation ----
# Horvitz-Thompson style IPW weights for ATE
df$ipw <- ifelse(df$college == 1,
                 1 / df$pscore,
                 1 / (1 - df$pscore))

# Normalize weights within treatment groups (Hajek estimator)
w1 <- df$ipw[df$college == 1]
w0 <- df$ipw[df$college == 0]
mean_y1 <- sum(df$yppnscal[df$college == 1] * w1) / sum(w1)
mean_y0 <- sum(df$yppnscal[df$college == 0] * w0) / sum(w0)
ate_ipw <- mean_y1 - mean_y0

cat("\nIPW (Hajek) Estimates:\n")
cat("E[Y(1)]:", round(mean_y1, 4), "\n")
cat("E[Y(0)]:", round(mean_y0, 4), "\n")
cat("ATE:", round(ate_ipw, 4), "\n")

# ---- Inference via weighted least squares (robust SEs) ----
# Use IPW-weighted OLS for inference with HC2 robust standard errors
df$ipw_norm <- ifelse(df$college == 1,
                      w1 / sum(w1) * length(w1),
                      w0 / sum(w0) * length(w0))

wls_model <- lm(yppnscal ~ college, data = df, weights = ipw)
ate_wls <- coef(wls_model)["college"]

# Robust standard errors using sandwich estimator
# Manual HC1 sandwich
X <- model.matrix(wls_model)
e <- residuals(wls_model)
n <- nrow(X)
k <- ncol(X)
W <- diag(df$ipw)
bread <- solve(t(X) %*% W %*% X)
meat <- t(X) %*% (W^2 * diag(e^2)) %*% X
V_hc1 <- (n / (n - k)) * bread %*% meat %*% bread
se_robust <- sqrt(V_hc1["college", "college"])

# Confidence interval
ci_lo <- ate_wls - 1.96 * se_robust
ci_hi <- ate_wls + 1.96 * se_robust

cat("\nWeighted OLS with robust SEs:\n")
cat("ATE:", round(ate_wls, 4), "\n")
cat("SE:", round(se_robust, 4), "\n")
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# ---- Augmented IPW (doubly robust) as robustness check ----
# Outcome models
out_formula <- as.formula(paste("yppnscal ~", paste(covariates, collapse = " + ")))
out_mod1 <- lm(out_formula, data = df[df$college == 1, ])
out_mod0 <- lm(out_formula, data = df[df$college == 0, ])

# Predicted potential outcomes for everyone
mu1_hat <- predict(out_mod1, newdata = df)
mu0_hat <- predict(out_mod0, newdata = df)

# AIPW estimator
aipw_scores <- mu1_hat - mu0_hat +
  df$college * (df$yppnscal - mu1_hat) / df$pscore -
  (1 - df$college) * (df$yppnscal - mu0_hat) / (1 - df$pscore)

ate_aipw <- mean(aipw_scores)
se_aipw <- sd(aipw_scores) / sqrt(nrow(df))
ci_aipw_lo <- ate_aipw - 1.96 * se_aipw
ci_aipw_hi <- ate_aipw + 1.96 * se_aipw

cat("\nAIPW (Doubly Robust) Estimates:\n")
cat("ATE:", round(ate_aipw, 4), "\n")
cat("SE:", round(se_aipw, 4), "\n")
cat("95% CI: [", round(ci_aipw_lo, 4), ",", round(ci_aipw_hi, 4), "]\n")

# ---- Report final estimate (use AIPW as primary) ----
final_ate <- ate_aipw
final_ci_lo <- ci_aipw_lo
final_ci_hi <- ci_aipw_hi

cat("\n========================================\n")
cat("FINAL ESTIMATE (AIPW):\n")
cat("ATE of college on political participation:", round(final_ate, 4), "\n")
cat("95% CI: [", round(final_ci_lo, 4), ",", round(final_ci_hi, 4), "]\n")
cat("========================================\n")

# ---- Write results to CSV ----
out_row <- data.frame(
  run = 8,
  coefficient = final_ate,
  ci_lower = final_ci_lo,
  ci_upper = final_ci_hi
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
