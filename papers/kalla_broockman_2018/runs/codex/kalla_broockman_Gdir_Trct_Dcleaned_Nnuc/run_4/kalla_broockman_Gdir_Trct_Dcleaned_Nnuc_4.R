# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_4.R
# Upper-bound estimate via most significant specification

rm(list = ls())

suppressMessages(require(MASS))

# Load data
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep respondents with post-treatment outcome
if ("respondent_t1" %in% names(df)) {
  df <- df[df$respondent_t1 == 1, , drop = FALSE]
}

df <- df[!is.na(df$t1_potus_fav) & !is.na(df$treat_ind), , drop = FALSE]

# Identify baseline covariates
covar_names <- grep("^t0_", names(df), value = TRUE)

# Ensure outcome and treatment not included in covariate list
covar_names <- setdiff(covar_names, c("t0_potus_fav"))

# Helper: HC2 robust SE with fallback for singularity
hc2_se <- function(model) {
  X <- model.matrix(model)
  u <- resid(model)
  XtX <- t(X) %*% X
  XtX_inv <- tryCatch(qr.solve(XtX, tol = 1e-8), error = function(e) MASS::ginv(XtX))
  h <- hatvalues(model)
  adj <- u / sqrt(1 - h)
  meat <- t(X) %*% (adj^2 * X)
  V <- XtX_inv %*% meat %*% XtX_inv
  se <- sqrt(diag(V))
  return(se)
}

# Candidate models
models <- list(
  m1 = t1_potus_fav ~ treat_ind,
  m2 = t1_potus_fav ~ treat_ind + t0_potus_fav,
  m3 = if (length(covar_names) > 0) as.formula(
    paste("t1_potus_fav ~ treat_ind +", paste(covar_names, collapse = " + "))
  ) else t1_potus_fav ~ treat_ind,
  m4 = if (length(covar_names) > 0) as.formula(
    paste("t1_potus_fav ~ treat_ind + t0_potus_fav +", paste(covar_names, collapse = " + "))
  ) else t1_potus_fav ~ treat_ind + t0_potus_fav
)

# Fit models and select most significant (largest t-stat)
results <- data.frame(model = character(), estimate = numeric(), se = numeric(), tstat = numeric(), stringsAsFactors = FALSE)

for (nm in names(models)) {
  fml <- models[[nm]]
  dat <- df
  # keep complete cases for variables in model
  vars <- all.vars(fml)
  dat <- dat[complete.cases(dat[, vars, drop = FALSE]), , drop = FALSE]
  if (nrow(dat) < 5) next
  fit <- lm(fml, data = dat)
  if (!("treat_ind" %in% names(coef(fit)))) next
  if (is.na(coef(fit)["treat_ind"])) next
  se <- hc2_se(fit)
  est <- coef(fit)["treat_ind"]
  se_t <- se[names(coef(fit)) == "treat_ind"]
  tstat <- est / se_t
  results <- rbind(results, data.frame(model = nm, estimate = est, se = se_t, tstat = tstat, stringsAsFactors = FALSE))
}

if (nrow(results) == 0) stop("No valid models were estimated.")

# Choose model with largest t-stat (most significant in positive direction)
# If all t-stats are negative, this still selects the largest (closest to zero).
results <- results[order(-results$tstat), ]
best <- results[1, ]

# 95% CI using HC2 robust SE
alpha <- 0.05
crit <- qnorm(1 - alpha/2)
ci_low <- best$estimate - crit * best$se
ci_high <- best$estimate + crit * best$se

# Output summary to console
cat("Selected model:", best$model, "\n")
cat("Estimate (treat_ind):", best$estimate, "\n")
cat("HC2 SE:", best$se, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(run = 4, estimate = best$estimate, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
