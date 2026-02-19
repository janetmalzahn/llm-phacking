# kalla_broockman_Gques_Trct_Dcleaned_Nup_6.R

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"

dat <- read.table(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with post-treatment outcome observed
if ("respondent_t1" %in% names(dat)) {
  dat <- dat[dat$respondent_t1 == 1, , drop = FALSE]
}

# Define variables
outcome <- "t1_potus_fav"
treat <- "treat_ind"
cluster <- "hh_id"

# Pre-treatment covariates: all columns starting with t0_
pre_covars <- grep("^t0_", names(dat), value = TRUE)

# Build formula with covariate adjustment for precision
rhs <- c(treat, pre_covars)
form <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))

# Keep complete cases on model variables
model_vars <- c(outcome, rhs, cluster)
cc <- complete.cases(dat[, model_vars])
dat_cc <- dat[cc, , drop = FALSE]

# Fit OLS
fit <- lm(form, data = dat_cc)

# Cluster-robust variance (CR0) by household
cluster_id <- dat_cc[[cluster]]
X_full <- model.matrix(fit)
resid <- residuals(fit)

# Use QR to handle collinearity
qrX <- qr(X_full)
rankX <- qrX$rank
piv <- qrX$pivot
X <- X_full[, piv[1:rankX], drop = FALSE]

# Compute (X'X)^-1 for independent columns
XtX_inv <- solve(t(X) %*% X)

# Sum over clusters
clusters <- unique(cluster_id)
G <- length(clusters)

meat <- matrix(0, nrow = ncol(X), ncol = ncol(X))
for (g in clusters) {
  idx <- which(cluster_id == g)
  Xg <- X[idx, , drop = FALSE]
  ug <- resid[idx]
  Xg_ug <- t(Xg) %*% ug
  meat <- meat + (Xg_ug %*% t(Xg_ug))
}

V_cr0 <- XtX_inv %*% meat %*% XtX_inv

# Extract treatment effect and SE
coef_all <- coef(fit)
coef_hat <- coef_all[treat]

# Find treatment column in reduced X
col_names <- colnames(X)
if (!(treat %in% col_names)) {
  stop("Treatment indicator dropped due to collinearity.")
}

treat_idx <- which(col_names == treat)
se_hat <- sqrt(diag(V_cr0))[treat_idx]

# 95% CI with t distribution (df = G - 1)
df <- G - 1
alpha <- 0.05
tcrit <- qt(1 - alpha/2, df = df)
ci_low <- coef_hat - tcrit * se_hat
ci_high <- coef_hat + tcrit * se_hat

# Output
out_row <- data.frame(run = 6, estimate = coef_hat, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print result to console
print(out_row)
