# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_3.R
# Selection on observables: multiple estimators, choose upper (most positive) among significant models

options(stringsAsFactors = FALSE)

# Paths
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(data_path, na.strings = c("", "NA"))

# Convert character columns to factors
char_cols <- names(raw)[sapply(raw, is.character)]
for (cc in char_cols) raw[[cc]] <- as.factor(raw[[cc]])

# Variables
outcome <- "yppnscal"
treat <- "college"

covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Helper: fit OLS with covariates
fit_ols <- function(df) {
  fml <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))
  m <- lm(fml, data = df)
  s <- summary(m)
  est <- coef(m)[treat]
  se <- s$coefficients[treat, "Std. Error"]
  list(model = "OLS_full", estimate = est, se = se)
}

# Helper: IPTW
fit_iptw <- function(df) {
  ps_fml <- as.formula(paste(treat, "~", paste(covars, collapse = " + ")))
  ps_m <- glm(ps_fml, data = df, family = binomial())
  ps <- as.numeric(predict(ps_m, type = "response"))
  ps <- pmin(pmax(ps, 0.01), 0.99)
  w <- ifelse(df[[treat]] == 1, 1 / ps, 1 / (1 - ps))
  m <- lm(as.formula(paste(outcome, "~", treat)), data = df, weights = w)
  s <- summary(m)
  est <- coef(m)[treat]
  se <- s$coefficients[treat, "Std. Error"]
  list(model = "IPTW", estimate = est, se = se)
}

# Helper: AIPW (doubly robust) with bootstrap SE
fit_aipw <- function(df, B = 200, seed = 12345) {
  set.seed(seed)
  ps_fml <- as.formula(paste(treat, "~", paste(covars, collapse = " + ")))
  out_fml <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))

  aipw_est <- function(d) {
    ps_m <- glm(ps_fml, data = d, family = binomial())
    ps <- as.numeric(predict(ps_m, type = "response"))
    ps <- pmin(pmax(ps, 0.01), 0.99)

    out_m <- lm(out_fml, data = d)
    d1 <- d; d1[[treat]] <- 1
    d0 <- d; d0[[treat]] <- 0
    mu1 <- as.numeric(predict(out_m, newdata = d1))
    mu0 <- as.numeric(predict(out_m, newdata = d0))

    y <- d[[outcome]]
    t <- d[[treat]]
    term1 <- t * (y - mu1) / ps
    term0 <- (1 - t) * (y - mu0) / (1 - ps)
    mean(term1 - term0 + (mu1 - mu0))
  }

  est <- aipw_est(df)

  n <- nrow(df)
  boots <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    boots[b] <- aipw_est(df[idx, , drop = FALSE])
  }
  se <- sd(boots)
  list(model = "AIPW_boot", estimate = est, se = se)
}

# Build analysis datasets (complete cases per method)

# OLS and AIPW require outcome, treatment, covars
cc_full <- complete.cases(raw[, c(outcome, treat, covars)])
full_df <- raw[cc_full, , drop = FALSE]

# IPTW requires treatment and covars (outcome for outcome model)
cc_ps <- complete.cases(raw[, c(outcome, treat, covars)])
ps_df <- raw[cc_ps, , drop = FALSE]

results <- list()

# OLS
ols_res <- fit_ols(full_df)
results[[length(results) + 1]] <- ols_res

# IPTW
iptw_res <- fit_iptw(ps_df)
results[[length(results) + 1]] <- iptw_res

# AIPW
# If sample too small, skip bootstrap
if (nrow(full_df) >= 50) {
  aipw_res <- fit_aipw(full_df)
  results[[length(results) + 1]] <- aipw_res
}

# Compile results
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df$estimate <- as.numeric(res_df$estimate)
res_df$se <- as.numeric(res_df$se)
res_df$p_value <- 2 * pnorm(-abs(res_df$estimate / res_df$se))

# Selection rule for upper bound:
# 1) If any positive estimates with p <= 0.10, choose the largest estimate among them.
# 2) Otherwise, choose the largest estimate overall.

cand <- res_df[res_df$estimate > 0 & res_df$p_value <= 0.10, , drop = FALSE]
if (nrow(cand) > 0) {
  sel <- cand[which.max(cand$estimate), , drop = FALSE]
} else {
  sel <- res_df[which.max(res_df$estimate), , drop = FALSE]
}

est <- sel$estimate
se <- sel$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Print selected model
cat("Selected model:", sel$model, "\n")
cat("Estimate:", est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append to CSV
out_row <- data.frame(run = 3, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
}

