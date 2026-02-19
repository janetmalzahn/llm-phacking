# kam_palmer_Gques_Tsoo_Dcleaned_Nno_9.R
# Selection on observables estimate for college on political participation

options(stringsAsFactors = FALSE)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
Dat <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify variables
outcome_var <- "yppnscal"
treat_var <- "college"
id_var <- "interviewid"

covar_vars <- c(
  grep("^y1965_", names(Dat), value = TRUE),
  grep("^p1965_", names(Dat), value = TRUE)
)

# Keep needed columns
needed_vars <- unique(c(outcome_var, treat_var, covar_vars))
Dat_sub <- Dat[, needed_vars]

# Drop rows with missing values in any needed variable
Dat_cc <- Dat_sub[complete.cases(Dat_sub), ]

# Convert treatment to numeric 0/1 if needed
if (!is.numeric(Dat_cc[[treat_var]])) {
  Dat_cc[[treat_var]] <- as.numeric(Dat_cc[[treat_var]])
}

# Convert covariates: characters to factors; low-unique numeric to factors
for (v in covar_vars) {
  x <- Dat_cc[[v]]
  if (is.character(x)) {
    Dat_cc[[v]] <- as.factor(x)
  } else if (is.numeric(x) || is.integer(x)) {
    uniq_n <- length(unique(x))
    if (uniq_n <= 10) {
      Dat_cc[[v]] <- as.factor(x)
    } else {
      Dat_cc[[v]] <- as.numeric(x)
    }
  }
}

# Build formula
rhs <- paste(c(treat_var, covar_vars), collapse = " + ")
form <- as.formula(paste(outcome_var, "~", rhs))

# Fit OLS
fit <- lm(form, data = Dat_cc)

# Robust HC2 variance with rank-deficiency handling
X <- model.matrix(fit)
resid <- residuals(fit)
h <- hatvalues(fit)
adj <- resid^2 / pmax(1 - h, .Machine$double.eps)

qrX <- qr(X)
keep <- qrX$pivot[seq_len(qrX$rank)]
Xr <- X[, keep, drop = FALSE]

XtX_inv <- solve(t(Xr) %*% Xr)
vcov_hc2_r <- XtX_inv %*% (t(Xr) %*% (Xr * adj)) %*% XtX_inv

# Extract coefficient and robust SE for treatment
coef_est <- coef(fit)[treat_var]
colnames_r <- colnames(Xr)
if (!(treat_var %in% colnames_r)) {
  stop("Treatment variable is not estimable due to collinearity.")
}
se_est <- sqrt(diag(vcov_hc2_r))[treat_var]

# 95% CI
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_low <- coef_est - z * se_est
ci_high <- coef_est + z * se_est

# Print
cat("Estimated ATE (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("N used:", nrow(Dat_cc), "\n")

# Append to output CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
row_out <- data.frame(run = 9, estimate = coef_est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_file)) {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
