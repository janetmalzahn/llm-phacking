# Selection on observables analysis for political socialization study

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
dat <- read.csv(input_path)

# Identify variables
outcome_var <- "yppnscal"
treat_var <- "college"
id_var <- "interviewid"

covar_names <- names(dat)[grepl("^(y1965_|p1965_)", names(dat))]

# Subset to analysis vars
analysis_df <- dat[, c(id_var, treat_var, outcome_var, covar_names)]

# Convert low-cardinality variables to factors for flexibility
for (v in covar_names) {
  x <- analysis_df[[v]]
  if (is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10) {
      analysis_df[[v]] <- factor(x)
    }
  } else {
    analysis_df[[v]] <- factor(x)
  }
}

# Keep complete cases for outcome, treatment, covariates
cc <- complete.cases(analysis_df[, c(treat_var, outcome_var, covar_names)])
analysis_df <- analysis_df[cc, ]

# Build design matrix once to keep consistent factor levels
x_formula <- as.formula(paste("~", paste(covar_names, collapse = " + ")))
X <- model.matrix(x_formula, data = analysis_df)

# Treatment and outcome
t <- analysis_df[[treat_var]]
y <- analysis_df[[outcome_var]]

# Propensity score model using glm.fit for stability
ps_fit <- glm.fit(x = X, y = t, family = binomial())
ps_coef <- ps_fit$coefficients
ps_coef[is.na(ps_coef)] <- 0
ps_hat <- as.numeric(plogis(X %*% ps_coef))

# Trim propensity scores to avoid extreme weights
ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)

# Outcome models (separate by treatment status)
mu1_fit <- lm.fit(x = X[t == 1, , drop = FALSE], y = y[t == 1])
mu0_fit <- lm.fit(x = X[t == 0, , drop = FALSE], y = y[t == 0])

mu1_coef <- mu1_fit$coefficients
mu0_coef <- mu0_fit$coefficients
mu1_coef[is.na(mu1_coef)] <- 0
mu0_coef[is.na(mu0_coef)] <- 0

mu1_hat <- as.numeric(X %*% mu1_coef)
mu0_hat <- as.numeric(X %*% mu0_coef)

# AIPW estimator for ATE
psi <- (t * (y - mu1_hat) / ps_hat + mu1_hat) - ((1 - t) * (y - mu0_hat) / (1 - ps_hat) + mu0_hat)
ate_hat <- mean(psi)

# Robust standard error via influence function
n <- length(psi)
se_hat <- sd(psi - ate_hat) / sqrt(n)

ci_lower <- ate_hat - 1.96 * se_hat
ci_upper <- ate_hat + 1.96 * se_hat

# Output results
cat(sprintf("ATE (AIPW): %.6f\n", ate_hat))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("N used: %d\n", n))

# Append to coefficient CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(run = 3, estimate = ate_hat, ci_lower = ci_lower, ci_upper = ci_upper)
if (file.exists(out_file)) {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}