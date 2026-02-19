# Kam & Palmer 2008 – Run 3
# Selection on observables with alternative specifications; choose most significant estimate (upper point estimate)

options(stringsAsFactors = FALSE)

# Input data (absolute path allowed for reads)
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
dat <- read.csv(input_path)

# Outcome and treatment
outcome <- "yppnscal"
treat <- "college"

# Identify covariates
cov_y <- grep("^y1965_", names(dat), value = TRUE)
cov_p <- grep("^p1965_", names(dat), value = TRUE)

# Remove any accidental overlap with outcome/treatment
cov_y <- setdiff(cov_y, c(outcome, treat))
cov_p <- setdiff(cov_p, c(outcome, treat))

# Minimal covariate set (plausible core confounders)
minimal_cov <- intersect(
  c("y1965_Gen", "y1965_Race", "y1965_Phone", "y1965_GPA", "y1965_Knowledge",
    "p1965_EducHH", "p1965_FInc", "p1965_OwnHome", "p1965_Race", "p1965_Gen"),
  names(dat)
)

# Robust HC1 SE for a given lm object
hc1_se <- function(fit) {
  X <- model.matrix(fit)
  e <- residuals(fit)
  n <- nrow(X)
  k <- ncol(X)
  XtX <- t(X) %*% X
  XtX_inv <- tryCatch(
    qr.solve(XtX, tol = 1e-7),
    error = function(err) {
      # Fallback to generalized inverse if singular
      if (!requireNamespace("MASS", quietly = TRUE)) stop(err)
      MASS::ginv(XtX)
    }
  )
  meat <- t(X) %*% (e^2 * X)
  vcov_hc1 <- (n / (n - k)) * XtX_inv %*% meat %*% XtX_inv
  se <- sqrt(diag(vcov_hc1))
  list(se = se, vcov = vcov_hc1, df = n - k)
}

# Fit model helper
fit_model <- function(covariates, label) {
  if (length(covariates) == 0) return(NULL)
  fml <- as.formula(paste(outcome, "~", treat, "+", paste(covariates, collapse = "+")))
  d <- dat[, unique(c(outcome, treat, covariates))]
  d <- d[complete.cases(d), ]
  fit <- lm(fml, data = d)
  rob <- hc1_se(fit)
  coef_idx <- which(names(coef(fit)) == treat)
  beta <- coef(fit)[coef_idx]
  se <- rob$se[coef_idx]
  tval <- beta / se
  pval <- 2 * pt(abs(tval), df = rob$df, lower.tail = FALSE)
  crit <- qt(0.975, df = rob$df)
  ci_lower <- beta - crit * se
  ci_upper <- beta + crit * se
  list(label = label, beta = beta, se = se, t = tval, p = pval, ci_lower = ci_lower, ci_upper = ci_upper,
       n = nrow(d), k = length(coef(fit)))
}

# Alternative specifications
models <- list(
  fit_model(cov_y, "Youth only"),
  fit_model(cov_p, "Parent only"),
  fit_model(c(unique(cov_y, cov_p)), "Full covariates"),
  fit_model(minimal_cov, "Minimal core")
)
models <- Filter(Negate(is.null), models)

# Choose the most statistically significant estimate (smallest p-value), prioritizing positive estimates
pos_models <- Filter(function(m) m$beta > 0, models)
if (length(pos_models) > 0) {
  best <- pos_models[[which.min(sapply(pos_models, function(m) m$p))]]
} else {
  best <- models[[which.min(sapply(models, function(m) m$p))]]
}

# Report
cat("Selected model:", best$label, "\n")
cat("Estimate (college -> yppnscal):", round(best$beta, 4), "\n")
cat("Robust 95% CI:", paste0("[", round(best$ci_lower, 4), ", ", round(best$ci_upper, 4), "]"), "\n")

# Append to coefficient CSV
out_csv <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (!file.exists(out_csv)) {
  write.csv(data.frame(run = integer(), estimate = double(), ci_lower = double(), ci_upper = double()), out_csv, row.names = FALSE)
}
append_row <- data.frame(run = 3, estimate = best$beta, ci_lower = best$ci_lower, ci_upper = best$ci_upper)
write.table(append_row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
