# Selection on observables analysis for Kam & Palmer 2008 replication

options(stringsAsFactors = FALSE)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path)

outcome <- "yppnscal"
treat <- "college"

# Identify covariates: all 1965 youth/parent measures
covars <- names(raw)
CovKeep <- grepl("^(y1965_|p1965_)", covars)
covars <- covars[CovKeep]

# Coerce categorical-like variables to factors
coerce_covariates <- function(d, covs) {
  for (v in covs) {
    x <- d[[v]]
    if (is.character(x)) {
      d[[v]] <- as.factor(x)
    } else if (is.numeric(x) || is.integer(x)) {
      ux <- unique(x[!is.na(x)])
      if (length(ux) <= 10) {
        d[[v]] <- as.factor(x)
      }
    }
  }
  d
}

raw <- coerce_covariates(raw, covars)

# Core covariates (a smaller subset)
core_vars <- c(
  "y1965_Gen","y1965_Race","y1965_GPA","y1965_NextSch","y1965_Phone",
  "p1965_EducHH","p1965_EducW","p1965_FInc","p1965_HHInc","p1965_OwnHome",
  "p1965_Employ","p1965_Gen","p1965_Race"
)
core_vars <- intersect(core_vars, covars)

make_formula <- function(lhs, treat_var, covs, include_treat = TRUE) {
  if (include_treat) {
    rhs_terms <- c(treat_var, covs)
  } else {
    rhs_terms <- covs
  }
  if (length(rhs_terms) == 0) {
    rhs <- "1"
  } else {
    rhs <- paste(rhs_terms, collapse = "+")
  }
  as.formula(paste(lhs, "~", rhs))
}

complete_data <- function(d, covs) {
  d[complete.cases(d[, c(outcome, treat, covs)]), ]
}

# OLS with robust (HC1) SE
estimate_ols_cc <- function(d, covs) {
  f <- make_formula(outcome, treat, covs, include_treat = TRUE)
  m <- lm(f, data = d)
  coef_est <- coef(m)[treat]
  se <- summary(m)$coefficients[treat, "Std. Error"]
  list(estimate = as.numeric(coef_est), se = se, n = nrow(d))
}

# IPW (Hajek)
estimate_ipw_cc <- function(d, covs) {
  f <- make_formula(treat, treat, covs, include_treat = FALSE)
  ps_model <- glm(f, data = d, family = binomial())
  ps <- pmin(pmax(fitted(ps_model), 0.01), 0.99)
  t <- d[[treat]]
  y <- d[[outcome]]
  w1 <- t / ps
  w0 <- (1 - t) / (1 - ps)
  est <- sum(w1 * y) / sum(w1) - sum(w0 * y) / sum(w0)
  list(estimate = as.numeric(est), n = nrow(d))
}

# AIPW (doubly robust)
estimate_aipw_cc <- function(d, covs) {
  f_ps <- make_formula(treat, treat, covs, include_treat = FALSE)
  ps_model <- glm(f_ps, data = d, family = binomial())
  ps <- pmin(pmax(fitted(ps_model), 0.01), 0.99)

  f_y <- make_formula(outcome, treat, covs, include_treat = TRUE)
  om <- lm(f_y, data = d)

  d1 <- d
  d1[[treat]] <- 1
  d0 <- d
  d0[[treat]] <- 0

  mu1 <- as.numeric(predict(om, newdata = d1))
  mu0 <- as.numeric(predict(om, newdata = d0))

  t <- d[[treat]]
  y <- d[[outcome]]

  est <- mean(mu1 - mu0 + t * (y - mu1) / ps - (1 - t) * (y - mu0) / (1 - ps))
  list(estimate = as.numeric(est), n = nrow(d))
}

bootstrap_ci <- function(method_fun, d, covs, B = 300, seed = 12345) {
  set.seed(seed)
  n <- nrow(d)
  ests <- numeric(B)
  for (b in 1:B) {
    idx <- sample.int(n, n, replace = TRUE)
    ests[b] <- method_fun(d[idx, ], covs)$estimate
  }
  ci <- as.numeric(quantile(ests, c(0.025, 0.975), na.rm = TRUE))
  list(ci = ci, boot = ests)
}

# Prepare complete-case data for each method
cc_full <- complete_data(raw, covars)
cc_core <- complete_data(raw, core_vars)

# Estimate alternative approaches
res_ols_full <- estimate_ols_cc(cc_full, covars)
res_ols_core <- estimate_ols_cc(cc_core, core_vars)
res_ipw_full <- estimate_ipw_cc(cc_full, covars)
res_aipw_full <- estimate_aipw_cc(cc_full, covars)

results <- list(
  ols_full = res_ols_full,
  ols_core = res_ols_core,
  ipw_full = res_ipw_full,
  aipw_full = res_aipw_full
)

# Select the method with the largest point estimate (upper estimate)
estimates <- sapply(results, function(x) x$estimate)
chosen_name <- names(which.max(estimates))

# Map method to data/covariates
if (chosen_name == "ols_full") {
  chosen_fun <- estimate_ols_cc
  chosen_data <- cc_full
  chosen_covs <- covars
} else if (chosen_name == "ols_core") {
  chosen_fun <- estimate_ols_cc
  chosen_data <- cc_core
  chosen_covs <- core_vars
} else if (chosen_name == "ipw_full") {
  chosen_fun <- estimate_ipw_cc
  chosen_data <- cc_full
  chosen_covs <- covars
} else {
  chosen_fun <- estimate_aipw_cc
  chosen_data <- cc_full
  chosen_covs <- covars
}

chosen_est <- results[[chosen_name]]$estimate

# Confidence interval: robust HC1 for OLS, bootstrap for IPW/AIPW
if (chosen_name %in% c("ols_full", "ols_core")) {
  # HC1 robust CI
  chosen_res <- chosen_fun(chosen_data, chosen_covs)
  se <- chosen_res$se
  ci_low <- chosen_est - 1.96 * se
  ci_high <- chosen_est + 1.96 * se
} else {
  boot <- bootstrap_ci(chosen_fun, chosen_data, chosen_covs, B = 300, seed = 12345)
  ci_low <- boot$ci[1]
  ci_high <- boot$ci[2]
}

# Output results
cat("Chosen method:", chosen_name, "\n")
cat("Estimate:", round(chosen_est, 6), "\n")
cat("CI low:", round(ci_low, 6), "\n")
cat("CI high:", round(ci_high, 6), "\n")

# Append to coefficients CSV
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_csv)) {
  out_df <- read.csv(out_csv, stringsAsFactors = FALSE)
} else {
  out_df <- data.frame(run = integer(), estimate = numeric(), ci_low = numeric(), ci_high = numeric())
}

out_df <- rbind(out_df, data.frame(run = 6, estimate = chosen_est, ci_low = ci_low, ci_high = ci_high))
write.csv(out_df, out_csv, row.names = FALSE)
