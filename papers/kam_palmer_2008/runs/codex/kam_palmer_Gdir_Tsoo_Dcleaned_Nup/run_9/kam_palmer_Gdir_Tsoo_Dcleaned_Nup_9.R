# Selection on observables estimate for college effect on participation

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(input_path)) {
  stop("Data file not found at expected path: ", input_path)
}

d <- read.csv(input_path)

# Identify covariates (all 1965 youth and parent measures)
covars <- grep("^(y1965_|p1965_)", names(d), value = TRUE)

if (length(covars) == 0) {
  stop("No covariates found with prefixes y1965_ or p1965_.")
}

# Outcome and treatment
if (!all(c("yppnscal", "college") %in% names(d))) {
  stop("Outcome or treatment variable missing in data.")
}

# Regression adjustment with all pre-treatment covariates
form <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
fit <- lm(form, data = d)

# HC2 robust standard errors (no external packages)
X <- model.matrix(fit)

# Keep only linearly independent columns to avoid singularity
qrX <- qr(X)
rankX <- qrX$rank
keep <- qrX$pivot[seq_len(rankX)]
Xk <- X[, keep, drop = FALSE]

u <- residuals(fit)
h <- hatvalues(fit)
omega <- (u^2) / (1 - h)^2
Xw <- Xk * sqrt(omega)
meat <- crossprod(Xw)
XtX_inv <- solve(crossprod(Xk))
V_k <- XtX_inv %*% meat %*% XtX_inv

coef_names <- colnames(X)
coef_full <- coef(fit)

# Locate treatment in reduced design matrix
idx_k <- match("college", colnames(Xk))
if (is.na(idx_k)) {
  stop("Treatment coefficient not identified (college column dropped).")
}

est <- as.numeric(coef_full["college"])
se_est <- as.numeric(sqrt(diag(V_k))[idx_k])

# 95% CI using t critical value with residual df
alpha <- 0.05
df <- fit$df.residual
tcrit <- qt(1 - alpha / 2, df)
ci_lower <- est - tcrit * se_est
ci_upper <- est + tcrit * se_est

# Report in console
cat("Estimated ATE (college):", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
cat("N used:", nobs(fit), "\n")

# Append results to CSV in current working directory
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"

out_row <- data.frame(
  run = 9,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
