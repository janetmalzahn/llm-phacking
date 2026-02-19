# Selection on observables analysis for college attendance and public participation
options(stringsAsFactors = FALSE)

data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(data_path)

# Identify covariates
covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Coerce low-cardinality numeric covariates to factors
for (v in covariates) {
  vals <- df[[v]]
  if (is.numeric(vals)) {
    uniq <- unique(vals[!is.na(vals)])
    if (length(uniq) <= 10) {
      df[[v]] <- factor(vals)
    }
  }
}

# Ensure treatment is numeric 0/1
if (is.factor(df$college)) {
  df$college <- as.numeric(as.character(df$college))
}

# Regression adjustment (selection on observables)
formula_str <- paste("yppnscal ~ college +", paste(covariates, collapse = " + "))
model <- lm(as.formula(formula_str), data = df, na.action = na.omit)

# HC2 robust covariance matrix with rank-deficiency handling
hc2_vcov <- function(mod) {
  X_full <- model.matrix(mod)
  coef_full <- coef(mod)
  aliased <- is.na(coef_full)
  X <- X_full[, !aliased, drop = FALSE]
  e <- resid(mod)
  xtx <- t(X) %*% X
  inv_xtx <- qr.solve(xtx)
  h <- rowSums((X %*% inv_xtx) * X)
  omega <- (e^2) / (1 - h)
  meat <- t(X) %*% (X * omega)
  inv_xtx %*% meat %*% inv_xtx
}

vc <- hc2_vcov(model)

coef_name <- "college"
coef_full <- coef(model)
if (!coef_name %in% names(coef_full)) {
  stop("Treatment coefficient not found in model.")
}
if (is.na(coef_full[coef_name])) {
  stop("Treatment coefficient is aliased due to collinearity.")
}

est <- coef_full[coef_name]
coef_keep <- !is.na(coef_full)
se <- sqrt(diag(vc))[names(coef_full)[coef_keep] == coef_name]

df_resid <- df.residual(model)
crit <- qt(0.975, df = df_resid)
ci_low <- est - crit * se
ci_high <- est + crit * se

cat("Estimated effect of college on yppnscal:\n")
cat(sprintf("Estimate: %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"
out_row <- data.frame(run = 2, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", col.names = TRUE, row.names = FALSE, append = FALSE)
}
