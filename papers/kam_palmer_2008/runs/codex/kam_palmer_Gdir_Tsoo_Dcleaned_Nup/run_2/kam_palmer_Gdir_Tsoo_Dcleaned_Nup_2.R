# ATE of college attendance on political participation (selection on observables)

# Load data
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
codebook_path <- "./papers/kam_palmer_2008/data/political_socialisation_codebook.md"

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify variables
outcome_var <- "yppnscal"
treat_var <- "college"

covariate_vars <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Ensure treatment and outcome exist
stopifnot(outcome_var %in% names(df))
stopifnot(treat_var %in% names(df))

# Coerce characters to factors for covariates
for (v in covariate_vars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Coerce treatment to numeric 0/1 if logical/factor
if (is.logical(df[[treat_var]])) {
  df[[treat_var]] <- as.integer(df[[treat_var]])
}
if (is.factor(df[[treat_var]])) {
  df[[treat_var]] <- as.integer(df[[treat_var]]) - 1L
}

# Build analysis dataset (complete cases on outcome, treatment, covariates)
vars_used <- c(outcome_var, treat_var, covariate_vars)
analysis_df <- df[complete.cases(df[, vars_used]), vars_used]

# AIPW estimator function
estimate_ate_aipw <- function(d) {
  # Propensity model
  ps_formula <- as.formula(paste(treat_var, "~", paste(covariate_vars, collapse = " + ")))
  ps_mod <- glm(ps_formula, data = d, family = binomial())
  ehat <- as.numeric(predict(ps_mod, type = "response"))
  # Trim extreme propensities to stabilize
  ehat <- pmin(pmax(ehat, 0.01), 0.99)

  # Outcome models (separate by treatment)
  out_formula <- as.formula(paste(outcome_var, "~", paste(covariate_vars, collapse = " + ")))
  mod_t <- lm(out_formula, data = d[d[[treat_var]] == 1, , drop = FALSE])
  mod_c <- lm(out_formula, data = d[d[[treat_var]] == 0, , drop = FALSE])

  m1 <- as.numeric(predict(mod_t, newdata = d))
  m0 <- as.numeric(predict(mod_c, newdata = d))

  t <- d[[treat_var]]
  y <- d[[outcome_var]]

  ate <- mean(m1 - m0 + t * (y - m1) / ehat - (1 - t) * (y - m0) / (1 - ehat))
  return(ate)
}

set.seed(12345)

ate_hat <- estimate_ate_aipw(analysis_df)

# Bootstrap CI
B <- 500
n <- nrow(analysis_df)
boot_ates <- numeric(B)
for (b in seq_len(B)) {
  idx <- sample.int(n, n, replace = TRUE)
  boot_ates[b] <- estimate_ate_aipw(analysis_df[idx, , drop = FALSE])
}
ci_lower <- unname(quantile(boot_ates, 0.025, na.rm = TRUE))
ci_upper <- unname(quantile(boot_ates, 0.975, na.rm = TRUE))

# Report
cat(sprintf("ATE (AIPW): %.6f\n", ate_hat))
cat(sprintf("95%% CI (bootstrap percentile): [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(run = 2, estimate = ate_hat, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, row_out)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(row_out, out_file, row.names = FALSE)
}
