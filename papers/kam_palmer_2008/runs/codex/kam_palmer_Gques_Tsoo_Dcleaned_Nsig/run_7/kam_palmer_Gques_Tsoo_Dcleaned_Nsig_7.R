# kam_palmer_Gques_Tsoo_Dcleaned_Nsig_7.R
# Selection-on-observables estimation of college attendance on participation.

# Input data (allowed absolute path for reading)
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Output files (must be in working directory, relative paths)
coeff_out <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

# Load data
df <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates (all 1965 youth and parent variables)
covs <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Build analysis frame
vars <- c("yppnscal", "college", covs)
df2 <- df[, vars]

# Coerce treatment to numeric 0/1 if possible
df2$college <- as.numeric(df2$college)

# Heuristic: convert low-cardinality covariates to factors
for (v in covs) {
  if (is.character(df2[[v]])) {
    df2[[v]] <- as.factor(df2[[v]])
  } else if (is.numeric(df2[[v]]) || is.integer(df2[[v]])) {
    uniq <- length(unique(df2[[v]][!is.na(df2[[v]])]))
    if (uniq > 0 && uniq <= 10) {
      df2[[v]] <- as.factor(df2[[v]])
    }
  }
}

# Drop rows with missing values in model variables
df_cc <- df2[complete.cases(df2), ]

# Fit outcome regression (selection on observables)
fmla <- as.formula(paste("yppnscal ~ college +", paste(covs, collapse = " + ")))
fit <- lm(fmla, data = df_cc)

# HC2 robust variance (no external packages)
X <- model.matrix(fit)
u <- residuals(fit)
h <- hatvalues(fit)
# Avoid division by zero if any h == 1
h <- pmin(h, 0.999999)
W <- (u^2) / (1 - h)
# Drop collinear columns for stable inversion
qrX <- qr(X)
rank <- qrX$rank
keep <- qrX$pivot[1:rank]
Xr <- X[, keep, drop = FALSE]

XtX_inv <- solve(crossprod(Xr))
meat <- crossprod(Xr, Xr * W)
V_hat <- XtX_inv %*% meat %*% XtX_inv

# Extract coefficient and 95% CI for college
coef_idx <- which(colnames(Xr) == "college")
if (length(coef_idx) != 1) {
  stop("College coefficient not found or not unique.")
}

beta_hat <- coef(fit)["college"]
se_hat <- sqrt(V_hat[coef_idx, coef_idx])

n <- nrow(X)
p <- ncol(X)
df <- n - p
alpha <- 0.05
t_crit <- qt(1 - alpha / 2, df = df)
ci_low <- beta_hat - t_crit * se_hat
ci_high <- beta_hat + t_crit * se_hat

# Print results
cat("ATE (college) estimate:", beta_hat, "\n")
cat("Robust SE (HC2):", se_hat, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("N used:", n, "\n")

# Append to output CSV
out_row <- data.frame(run = 7, estimate = beta_hat, ci_low = ci_low, ci_high = ci_high)
if (file.exists(coeff_out)) {
  existing <- read.csv(coeff_out, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, coeff_out, row.names = FALSE)
} else {
  write.csv(out_row, coeff_out, row.names = FALSE)
}
