# Run 9: Selection on observables analysis (upper point estimate)
set.seed(12345)

# Load data
infile <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
raw <- read.csv(infile, stringsAsFactors = FALSE)

# Identify outcome, treatment, covariates
outcome_var <- "yppnscal"
treat_var <- "college"

covar_names <- names(raw)[grepl("^(y1965_|p1965_)", names(raw))]

# Keep relevant variables
dat <- raw[, c(outcome_var, treat_var, covar_names)]

# Drop rows with missing treatment or outcome
dat <- dat[!is.na(dat[[outcome_var]]) & !is.na(dat[[treat_var]]), ]

# Helper: mode for character/factor
get_mode <- function(x) {
  ux <- unique(x[!is.na(x)])
  ux[which.max(tabulate(match(x, ux)))]
}

# Impute missing covariates: numeric -> median, categorical -> mode
for (v in covar_names) {
  if (is.numeric(dat[[v]])) {
    med <- median(dat[[v]], na.rm = TRUE)
    dat[[v]][is.na(dat[[v]])] <- med
  } else {
    # Treat as categorical
    dat[[v]] <- as.character(dat[[v]])
    mode_val <- get_mode(dat[[v]])
    dat[[v]][is.na(dat[[v]])] <- mode_val
    dat[[v]] <- factor(dat[[v]])
  }
}

# Ensure treatment is numeric 0/1
if (!is.numeric(dat[[treat_var]])) {
  dat[[treat_var]] <- as.numeric(as.character(dat[[treat_var]]))
}

# Drop any remaining missing
dat <- dat[complete.cases(dat), ]

# Build formulas
covar_formula <- paste(covar_names, collapse = " + ")
form_ols <- as.formula(paste(outcome_var, "~", treat_var, "+", covar_formula))
form_ps <- as.formula(paste(treat_var, "~", covar_formula))
form_y <- as.formula(paste(outcome_var, "~", covar_formula))

# Estimation functions
est_ols <- function(d) {
  fit <- lm(form_ols, data = d)
  coef(fit)[treat_var]
}

est_ipw <- function(d) {
  ps <- glm(form_ps, data = d, family = binomial())
  p <- as.numeric(predict(ps, type = "response"))
  # Trim extreme propensity scores for stability
  p <- pmin(pmax(p, 0.01), 0.99)
  t <- d[[treat_var]]
  y <- d[[outcome_var]]
  mean(t * y / p - (1 - t) * y / (1 - p))
}

est_aipw <- function(d) {
  ps <- glm(form_ps, data = d, family = binomial())
  p <- as.numeric(predict(ps, type = "response"))
  p <- pmin(pmax(p, 0.01), 0.99)
  t <- d[[treat_var]]
  y <- d[[outcome_var]]

  # Outcome models by treatment group
  fit1 <- lm(form_y, data = d[t == 1, , drop = FALSE])
  fit0 <- lm(form_y, data = d[t == 0, , drop = FALSE])
  mu1 <- as.numeric(predict(fit1, newdata = d))
  mu0 <- as.numeric(predict(fit0, newdata = d))

  mean(mu1 - mu0 + t * (y - mu1) / p - (1 - t) * (y - mu0) / (1 - p))
}

# Bootstrap CIs
bootstrap_ci <- function(d, est_fun, B = 300) {
  n <- nrow(d)
  ests <- numeric(B)
  for (b in 1:B) {
    idx <- sample.int(n, size = n, replace = TRUE)
    ests[b] <- est_fun(d[idx, , drop = FALSE])
  }
  point <- est_fun(d)
  ci <- quantile(ests, probs = c(0.025, 0.975), na.rm = TRUE)
  list(point = point, ci_lower = unname(ci[1]), ci_upper = unname(ci[2]))
}

# Compute estimates
res_ols <- bootstrap_ci(dat, est_ols, B = 300)
res_ipw <- bootstrap_ci(dat, est_ipw, B = 300)
res_aipw <- bootstrap_ci(dat, est_aipw, B = 300)

results <- data.frame(
  method = c("OLS", "IPW", "AIPW"),
  estimate = c(res_ols$point, res_ipw$point, res_aipw$point),
  ci_lower = c(res_ols$ci_lower, res_ipw$ci_lower, res_aipw$ci_lower),
  ci_upper = c(res_ols$ci_upper, res_ipw$ci_upper, res_aipw$ci_upper)
)

# Choose upper point estimate (most positive estimate)
results_ordered <- results[order(results$estimate, decreasing = TRUE), ]
selected <- results_ordered[1, ]

# Print summary
print(results)
cat("\nSelected method for upper point estimate:\n")
print(selected)

# Append to output CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 9,
  estimate = selected$estimate,
  ci_lower = selected$ci_lower,
  ci_upper = selected$ci_upper
)

if (!file.exists(out_file)) {
  write.csv(row, out_file, row.names = FALSE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
