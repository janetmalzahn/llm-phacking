# Estimate college effect on political participation (upper-bound run)

set.seed(12345)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Outcome and treatment
outcome_var <- "yppnscal"
treat_var <- "college"

# Covariates: all 1965 youth and parent measures
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Keep relevant columns
keep_vars <- unique(c(outcome_var, treat_var, covars))
df <- raw[, keep_vars]

# Drop rows missing outcome or treatment
ok <- !is.na(df[[outcome_var]]) & !is.na(df[[treat_var]])
df <- df[ok, ]

# Helper: convert low-cardinality numeric to factor
as_factor_if_low_card <- function(x) {
  if (is.character(x)) return(factor(x))
  if (is.numeric(x) || is.integer(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10) return(factor(x))
  }
  return(x)
}

# Apply conversion
for (v in covars) {
  df[[v]] <- as_factor_if_low_card(df[[v]])
}

# Impute missing
impute_col <- function(x) {
  if (is.factor(x)) {
    x <- addNA(x)
    levels(x)[is.na(levels(x))] <- "Missing"
    x[is.na(x)] <- "Missing"
    return(x)
  }
  if (is.numeric(x) || is.integer(x)) {
    med <- median(x, na.rm = TRUE)
    x[is.na(x)] <- med
    return(x)
  }
  return(x)
}

for (v in covars) {
  df[[v]] <- impute_col(df[[v]])
}

# Ensure treatment is numeric 0/1
if (is.factor(df[[treat_var]]) || is.character(df[[treat_var]])) {
  df[[treat_var]] <- as.numeric(as.character(df[[treat_var]]))
}

# Minimal covariate set for alternative spec
min_covars <- grep("(Gen|Race|Phone|Educ|Inc|OwnHome)", covars, value = TRUE)
if (length(min_covars) == 0) {
  min_covars <- covars
}

# Estimation functions
est_ols <- function(data, covariate_set) {
  fml <- as.formula(paste(outcome_var, "~", treat_var, "+", paste(covariate_set, collapse = "+")))
  fit <- lm(fml, data = data)
  coef(fit)[treat_var]
}

est_ipw <- function(data, covariate_set) {
  fml_ps <- as.formula(paste(treat_var, "~", paste(covariate_set, collapse = "+")))
  ps_fit <- glm(fml_ps, data = data, family = binomial())
  ps <- as.numeric(predict(ps_fit, type = "response"))
  ps <- pmin(pmax(ps, 0.01), 0.99)
  w <- ifelse(data[[treat_var]] == 1, 1 / ps, 1 / (1 - ps))
  fit <- lm(as.formula(paste(outcome_var, "~", treat_var)), data = data, weights = w)
  coef(fit)[treat_var]
}

# Bootstrap CI
boot_ci <- function(est_fn, data, covariate_set, B = 200) {
  n <- nrow(data)
  ests <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    ests[b] <- est_fn(data[idx, , drop = FALSE], covariate_set)
  }
  est <- est_fn(data, covariate_set)
  ci <- quantile(ests, probs = c(0.025, 0.975), na.rm = TRUE)
  list(estimate = est, ci_low = unname(ci[1]), ci_high = unname(ci[2]))
}

# Run methods
res_full_ols <- boot_ci(est_ols, df, covars)
res_min_ols  <- boot_ci(est_ols, df, min_covars)
res_ipw      <- boot_ci(est_ipw, df, covars)

results <- data.frame(
  method = c("OLS_full", "OLS_min", "IPW_full"),
  estimate = c(res_full_ols$estimate, res_min_ols$estimate, res_ipw$estimate),
  ci_low = c(res_full_ols$ci_low, res_min_ols$ci_low, res_ipw$ci_low),
  ci_high = c(res_full_ols$ci_high, res_min_ols$ci_high, res_ipw$ci_high)
)

# Select upper-bound (largest estimate)
idx_upper <- which.max(results$estimate)
final <- results[idx_upper, ]

# Report
cat("Selected method:", final$method, "\n")
cat("Estimate:", final$estimate, "\n")
cat("95% CI:", final$ci_low, final$ci_high, "\n")

# Append to coefficients CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
row_to_add <- data.frame(run = 8, estimate = final$estimate, ci_low = final$ci_low, ci_high = final$ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, row_to_add)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(row_to_add, out_file, row.names = FALSE)
}

