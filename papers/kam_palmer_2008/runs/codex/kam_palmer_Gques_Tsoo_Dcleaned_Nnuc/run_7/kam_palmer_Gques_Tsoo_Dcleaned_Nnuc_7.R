# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_7.R

# Load data
data_path <- './papers/kam_palmer_2008/data/political_socialisation_data.csv'

raw <- read.csv(data_path)

outcome <- 'yppnscal'
treat <- 'college'

covars <- grep('^(y1965_|p1965_)', names(raw), value = TRUE)

# Helper: factorize low-unique numeric variables
factorize_low_unique <- function(df, vars, threshold = 10) {
  out <- df
  for (v in vars) {
    if (!v %in% names(out)) next
    x <- out[[v]]
    if (is.numeric(x)) {
      uniq <- length(unique(x[!is.na(x)]))
      if (uniq > 0 && uniq <= threshold) {
        out[[v]] <- as.factor(x)
      }
    } else if (is.character(x)) {
      out[[v]] <- as.factor(x)
    }
  }
  out
}

# Helper: fit lm and extract estimate + SE for treatment
fit_lm_extract <- function(df, formula_str, weights = NULL) {
  f <- as.formula(formula_str)
  if (is.null(weights)) {
    m <- lm(f, data = df)
  } else {
    m <- lm(f, data = df, weights = weights)
  }
  s <- summary(m)
  est <- s$coefficients[treat, 'Estimate']
  se <- s$coefficients[treat, 'Std. Error']
  p <- s$coefficients[treat, 'Pr(>|t|)']
  list(est = est, se = se, p = p)
}

results <- list()

# Model 1: OLS with all covariates (numeric as-is)
vars_m1 <- c(outcome, treat, covars)
d1 <- raw[, vars_m1]
d1 <- d1[complete.cases(d1), ]
if (nrow(d1) > 0) {
  f1 <- paste(outcome, '~', treat, '+', paste(covars, collapse = ' + '))
  results[['ols_full_numeric']] <- fit_lm_extract(d1, f1)
}

# Model 2: OLS with factorized low-unique covariates
raw_f <- factorize_low_unique(raw, covars, threshold = 10)
d2 <- raw_f[, vars_m1]
d2 <- d2[complete.cases(d2), ]
if (nrow(d2) > 0) {
  f2 <- paste(outcome, '~', treat, '+', paste(covars, collapse = ' + '))
  results[['ols_full_factorized']] <- fit_lm_extract(d2, f2)
}

# Model 3: IPW using propensity score (numeric covariates)
# Use complete cases for covariates + treatment + outcome
vars_ps <- c(outcome, treat, covars)
d3 <- raw[, vars_ps]
d3 <- d3[complete.cases(d3), ]
if (nrow(d3) > 0) {
  f_ps <- paste(treat, '~', paste(covars, collapse = ' + '))
  ps_model <- glm(as.formula(f_ps), data = d3, family = binomial())
  ps <- ps_model$fitted.values
  # Stabilized weights
  p_treat <- mean(d3[[treat]] == 1)
  w <- ifelse(d3[[treat]] == 1, p_treat / ps, (1 - p_treat) / (1 - ps))
  results[['ipw']] <- fit_lm_extract(d3, paste(outcome, '~', treat), weights = w)
}

# Model 4: Reduced covariate set (demographics + SES + basic achievement)
reduced_covars <- c(
  'y1965_Phone','y1965_Gen','y1965_Race','y1965_GPA','y1965_NextSch',
  'p1965_Gen','p1965_Race','p1965_EducHH','p1965_EducW','p1965_FInc','p1965_HHInc','p1965_OwnHome','p1965_Employ'
)
reduced_covars <- intersect(reduced_covars, names(raw))
if (length(reduced_covars) > 0) {
  vars_m4 <- c(outcome, treat, reduced_covars)
  d4 <- raw[, vars_m4]
  d4 <- d4[complete.cases(d4), ]
  if (nrow(d4) > 0) {
    f4 <- paste(outcome, '~', treat, '+', paste(reduced_covars, collapse = ' + '))
    results[['ols_reduced']] <- fit_lm_extract(d4, f4)
  }
}

# Choose upper point estimate (maximum estimate)
res_df <- data.frame(
  model = names(results),
  estimate = sapply(results, function(x) x$est),
  se = sapply(results, function(x) x$se),
  p = sapply(results, function(x) x$p),
  stringsAsFactors = FALSE
)

if (nrow(res_df) == 0) {
  stop('No valid models were estimated. Check data for missingness.')
}

best_idx <- which.max(res_df$estimate)
best <- res_df[best_idx, ]

ci_low <- best$estimate - 1.96 * best$se
ci_high <- best$estimate + 1.96 * best$se

cat('Selected model (upper estimate):', best$model, '\n')
cat('Estimate:', best$estimate, '\n')
cat('CI:', ci_low, ci_high, '\n')

# Append to coefficient CSV
out_file <- 'kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv'
new_row <- data.frame(
  run = 7,
  estimate = best$estimate,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_file)) {
  existing <- tryCatch(read.csv(out_file), error = function(e) NULL)
  if (!is.null(existing)) {
    # Align columns if needed
    missing_cols <- setdiff(names(existing), names(new_row))
    for (mc in missing_cols) new_row[[mc]] <- NA
    new_row <- new_row[, names(existing), drop = FALSE]
    combined <- rbind(existing, new_row)
    write.csv(combined, out_file, row.names = FALSE)
  } else {
    write.csv(new_row, out_file, row.names = FALSE)
  }
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}

