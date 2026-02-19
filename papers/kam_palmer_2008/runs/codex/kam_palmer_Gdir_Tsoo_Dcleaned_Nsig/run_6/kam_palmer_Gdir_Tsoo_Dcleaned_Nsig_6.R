# kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_6.R

# Selection on observables design: regression adjustment with rich 1965 covariates

# Paths
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Identify variables
outcome <- "yppnscal"
treat <- "college"

covariates <- names(raw)[grepl("^(y1965_|p1965_)", names(raw))]

# Build analysis dataset
vars_needed <- unique(c(outcome, treat, covariates))

dat <- raw[, vars_needed]

# Convert character columns to factors
for (v in names(dat)) {
  if (is.character(dat[[v]])) {
    dat[[v]] <- as.factor(dat[[v]])
  }
}

# Drop rows with missing values in analysis variables
analysis_dat <- na.omit(dat)

# Fit regression adjustment model
form <- as.formula(paste(outcome, "~", treat, "+", paste(covariates, collapse = " + ")))
model <- lm(form, data = analysis_dat)

# Robust (HC1) variance estimator without external packages
X <- model.matrix(model)
resid <- residuals(model)

n <- nrow(X)
k <- ncol(X)

# Handle rank deficiency by working with independent columns only
qrX <- qr(X)
rank <- qrX$rank
piv <- qrX$pivot[seq_len(rank)]
Xr <- X[, piv, drop = FALSE]

XtX_inv <- solve(t(Xr) %*% Xr)
meat <- t(Xr) %*% (diag(as.vector(resid^2)) %*% Xr)
vcov_hc1_r <- (n / (n - rank)) * XtX_inv %*% meat %*% XtX_inv

# Map back to full coefficient vector
vcov_hc1 <- matrix(NA_real_, nrow = k, ncol = k)
vcov_hc1[piv, piv] <- vcov_hc1_r
colnames(vcov_hc1) <- colnames(X)
rownames(vcov_hc1) <- colnames(X)

# Extract treatment effect, SE, and 95% CI
coef_est <- coef(model)[treat]
se_hc1 <- sqrt(diag(vcov_hc1))[treat]

alpha <- 0.05
t_crit <- qt(1 - alpha / 2, df = n - k)

ci_low <- coef_est - t_crit * se_hc1
ci_high <- coef_est + t_crit * se_hc1

# Report
cat("Treatment effect (college):", coef_est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append results to CSV
out_row <- data.frame(run = 6, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

write.table(
  out_row,
  file = out_file,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_file),
  append = file.exists(out_file)
)
