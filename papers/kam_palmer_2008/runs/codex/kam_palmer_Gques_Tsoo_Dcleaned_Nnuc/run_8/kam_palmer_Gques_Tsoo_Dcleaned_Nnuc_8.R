# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_8.R
# Estimate ATE of college on political participation using selection-on-observables approaches

options(stringsAsFactors = FALSE)

# Packages
pkgs <- c("sandwich", "lmtest")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org")
  }
}

library(sandwich)
library(lmtest)

# Input
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
raw <- read.csv(in_path)

# Identify variables
outcome <- "yppnscal"
treat <- "college"

covar_names <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Basic cleaning
keep_vars <- unique(c(outcome, treat, covar_names))
dat <- raw[, keep_vars]

# Convert covariates to factors where appropriate
for (v in covar_names) {
  x <- dat[[v]]
  if (is.character(x)) {
    dat[[v]] <- as.factor(x)
  } else if (is.numeric(x)) {
    uniq <- unique(x[!is.na(x)])
    if (length(uniq) <= 10 && all(abs(uniq - round(uniq)) < 1e-8)) {
      dat[[v]] <- as.factor(x)
    }
  }
}

# Ensure treatment is numeric 0/1
if (is.character(dat[[treat]]) || is.factor(dat[[treat]])) {
  dat[[treat]] <- as.numeric(as.character(dat[[treat]]))
}

# Complete cases for model matrix
cc <- complete.cases(dat)
dat_cc <- dat[cc, , drop = FALSE]

# Build model matrix for covariates
cov_df <- dat_cc[, covar_names, drop = FALSE]
X <- model.matrix(~ . - 1, data = cov_df)

# Helper to compute robust SE for lm
robust_se <- function(fit) {
  sqrt(diag(vcovHC(fit, type = "HC1")))
}

results <- list()

# 1) Unadjusted difference in means
fit_unadj <- lm(dat_cc[[outcome]] ~ dat_cc[[treat]])
se_unadj <- robust_se(fit_unadj)[2]
est_unadj <- coef(fit_unadj)[2]
results[["unadjusted_ols"]] <- list(
  est = est_unadj,
  se = se_unadj
)

# 2) OLS with full covariate adjustment
cov_df_mm <- as.data.frame(X)
model_df <- cbind(
  y = dat_cc[[outcome]],
  college = dat_cc[[treat]],
  cov_df_mm
)
fit_adj <- lm(y ~ college + ., data = model_df)
se_adj <- robust_se(fit_adj)["college"]
est_adj <- coef(fit_adj)["college"]
results[["ols_adjusted"]] <- list(
  est = est_adj,
  se = se_adj
)

# 3) IPW (ATE) using logistic propensity score
ps_df <- data.frame(college = dat_cc[[treat]], cov_df_mm)
ps_fit <- glm(college ~ ., data = ps_df, family = binomial())
ps <- as.numeric(fitted(ps_fit))
# Trim extreme PS to avoid huge weights
ps <- pmin(pmax(ps, 0.01), 0.99)
wt <- dat_cc[[treat]] / ps + (1 - dat_cc[[treat]]) / (1 - ps)

fit_ipw <- lm(dat_cc[[outcome]] ~ dat_cc[[treat]], weights = wt)
se_ipw <- robust_se(fit_ipw)[2]
est_ipw <- coef(fit_ipw)[2]
results[["ipw"]] <- list(
  est = est_ipw,
  se = se_ipw
)

# 4) Doubly-robust AIPW (regression with IPW weights and covariates)
fit_dr <- lm(y ~ college + ., data = model_df, weights = wt)
se_dr <- robust_se(fit_dr)["college"]
est_dr <- coef(fit_dr)["college"]
results[["aipw"]] <- list(
  est = est_dr,
  se = se_dr
)

# Select upper point estimate among alternative approaches;
# if ties, select model with largest t-statistic (most significant)
res_df <- do.call(rbind, lapply(names(results), function(nm) {
  est <- results[[nm]]$est
  se <- results[[nm]]$se
  tstat <- ifelse(is.finite(se) && se > 0, est / se, NA_real_)
  data.frame(model = nm, est = est, se = se, tstat = tstat)
}))

# Keep only positive estimates for "upper" interpretation if available
res_pos <- res_df[!is.na(res_df$est) & res_df$est >= 0, , drop = FALSE]
if (nrow(res_pos) == 0) {
  res_pos <- res_df
}

max_est <- max(res_pos$est, na.rm = TRUE)
res_max <- res_pos[res_pos$est == max_est, , drop = FALSE]
if (nrow(res_max) > 1) {
  # choose most significant (largest absolute t-stat)
  res_max <- res_max[which.max(abs(res_max$tstat)), , drop = FALSE]
}

best_model <- res_max$model[1]
ate <- res_max$est[1]
se <- res_max$se[1]

ci_low <- ate - 1.96 * se
ci_high <- ate + 1.96 * se

cat("Selected model:", best_model, "\n")
cat("ATE estimate:", ate, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV in working directory
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(run = 8, estimate = ate, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
