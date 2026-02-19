# Selection-on-observables analysis for political socialisation data
# Prompt ID: kam_palmer_Gdir_Tsoo_Dcleaned_Nno | Run: 8

# Read data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
df <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Keep required variables
vars <- c("yppnscal", "college", covars)
df_sub <- df[, vars]

# Drop rows with missing data
keep <- complete.cases(df_sub)
df_sub <- df_sub[keep, ]

# Convert character columns to factors
char_cols <- sapply(df_sub, is.character)
if (any(char_cols)) {
  df_sub[char_cols] <- lapply(df_sub[char_cols], as.factor)
}

# Fit linear model with selection on observables
model <- lm(yppnscal ~ college + ., data = df_sub)

# HC2 robust standard errors (no external packages)
robust_se_hc2 <- function(model_obj) {
  X <- model.matrix(model_obj)
  u <- residuals(model_obj)
  h <- hatvalues(model_obj)
  omega <- (u^2) / (1 - h)

  # Handle rank deficiency by using QR pivoting to keep independent columns
  qrX <- qr(X)
  rank <- qrX$rank
  pivot <- qrX$pivot[seq_len(rank)]
  Xr <- X[, pivot, drop = FALSE]

  XtX_inv <- solve(t(Xr) %*% Xr)
  V <- XtX_inv %*% (t(Xr) %*% (Xr * omega)) %*% XtX_inv
  se_r <- sqrt(diag(V))

  se <- rep(NA_real_, ncol(X))
  se[pivot] <- se_r
  names(se) <- colnames(X)
  se
}

se <- robust_se_hc2(model)
coef_college <- coef(model)["college"]
se_college <- se["college"]
if (is.na(se_college)) {
  stop("College coefficient is aliased (collinear); cannot compute robust SE.")
}

ci_low <- coef_college - 1.96 * se_college
ci_high <- coef_college + 1.96 * se_college

# Report target coefficient
cat("Estimated effect of college (robust HC2):", coef_college, "\n")
cat("95% CI:", ci_low, "to", ci_high, "\n")

# Append results to CSV
out_row <- data.frame(run = 8, estimate = coef_college, ci_lower = ci_low, ci_upper = ci_high)
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
