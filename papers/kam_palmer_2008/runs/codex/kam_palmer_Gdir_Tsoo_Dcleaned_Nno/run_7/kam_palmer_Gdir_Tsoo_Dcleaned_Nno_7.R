# Selection on observables: college attendance -> political participation
# Outputs: coefficient and 95% CI, append to CSV in working directory

# Input data path (allowed absolute path)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Output files (must be relative to working directory)
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"

# Read data
 df <- read.csv(data_path, stringsAsFactors = FALSE)

# Key variables
outcome_var <- "yppnscal"
treat_var <- "college"

# Covariates: all 1965 youth and parent measures
covars <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Coerce character columns to factor (for categorical controls)
for (v in names(df)) {
  if (is.character(df[[v]])) {
    df[[v]] <- factor(df[[v]])
  }
}

# Ensure treatment is numeric 0/1
if (is.factor(df[[treat_var]])) {
  df[[treat_var]] <- as.numeric(as.character(df[[treat_var]]))
}
if (is.character(df[[treat_var]])) {
  df[[treat_var]] <- as.numeric(df[[treat_var]])
}
if (is.logical(df[[treat_var]])) {
  df[[treat_var]] <- as.numeric(df[[treat_var]])
}

# Build formula
fml <- as.formula(paste(outcome_var, "~", treat_var, "+", paste(covars, collapse = " + ")))

# Keep complete cases for required variables
use_cols <- c(outcome_var, treat_var, covars)
d <- df[, use_cols]
d <- d[complete.cases(d), ]

# Fit OLS
fit <- lm(fml, data = d)

# Robust (HC1) standard errors with aliased columns removed
X <- model.matrix(fit)
res <- resid(fit)
coef_all <- coef(fit)
valid <- !is.na(coef_all)
Xr <- X[, valid, drop = FALSE]
coef_all <- coef_all[valid]
n <- nrow(Xr)
k <- ncol(Xr)
XtX_inv <- qr.solve(t(Xr) %*% Xr)
meat <- t(Xr) %*% (diag(as.numeric(res^2)) %*% Xr)
vcov_hc1 <- (n / (n - k)) * XtX_inv %*% meat %*% XtX_inv
se_hc1 <- sqrt(diag(vcov_hc1))

# Extract treatment effect
if (!(treat_var %in% names(coef_all))) {
  stop("Treatment variable coefficient not found; check coding of college.")
}
ate <- unname(coef_all[treat_var])
se_ate <- unname(se_hc1[which(names(coef_all) == treat_var)])
ci_low <- ate - 1.96 * se_ate
ci_high <- ate + 1.96 * se_ate

# Report
cat(sprintf("ATE (college): %.6f\n", ate))
cat(sprintf("95%% CI (HC1): [%.6f, %.6f]\n", ci_low, ci_high))

# Append results
out <- data.frame(run = 7, coef = ate, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_csv)) {
  write.table(out, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
