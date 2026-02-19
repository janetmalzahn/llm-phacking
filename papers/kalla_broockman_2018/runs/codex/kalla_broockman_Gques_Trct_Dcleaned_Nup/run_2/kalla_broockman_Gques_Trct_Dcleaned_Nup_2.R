# Load data

data_path <- "../../../data/NC_Canvass_2016.tab"

dat <- read.delim(data_path, sep = "\t", stringsAsFactors = FALSE)

# Keep follow-up respondents
if ("respondent_t1" %in% names(dat)) {
  dat <- dat[dat$respondent_t1 == 1 & !is.na(dat$respondent_t1), ]
}

# Identify covariates
all_t0 <- grep("^t0_", names(dat), value = TRUE)
# Ensure baseline outcome included only once
covars <- unique(all_t0)

# Build formula
formula_str <- paste("t1_potus_fav ~ treat_ind", if (length(covars) > 0) paste("+", paste(covars, collapse = " + ")) else "")
model_formula <- as.formula(formula_str)

# Convert character covariates to factors to avoid errors
for (v in covars) {
  if (is.character(dat[[v]])) {
    dat[[v]] <- as.factor(dat[[v]])
  }
}

# Fit model
model <- lm(model_formula, data = dat)

# Cluster-robust variance (CR1) by household
cluster <- dat$hh_id

cluster_vcov <- function(model, cluster) {
  coef_vec <- coef(model)
  keep <- !is.na(coef_vec)
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- residuals(model)
  cluster <- as.factor(cluster)
  K <- ncol(X)
  N <- nrow(X)
  clusters <- levels(cluster)
  M <- length(clusters)
  meat <- matrix(0, K, K)
  for (cl in clusters) {
    idx <- which(cluster == cl)
    Xc <- X[idx, , drop = FALSE]
    uc <- u[idx]
    meat <- meat + t(Xc) %*% (uc %*% t(uc)) %*% Xc
  }
  XtX <- t(X) %*% X
  XtX_inv <- tryCatch(solve(XtX), error = function(e) MASS::ginv(XtX))
  vcov <- XtX_inv %*% meat %*% XtX_inv
  # Small sample correction (CR1)
  vcov <- vcov * (M / (M - 1)) * ((N - 1) / (N - K))
  list(vcov = vcov, keep = keep)
}

vcov_out <- cluster_vcov(model, cluster)
vcov_cl <- vcov_out$vcov
keep <- vcov_out$keep

coef_vec <- coef(model)[keep]
se <- sqrt(diag(vcov_cl))

# Extract treatment effect and 95% CI
coef_est <- coef_vec["treat_ind"]
se_est <- se["treat_ind"]

M <- length(unique(as.factor(cluster)))
df <- M - 1
crit <- qt(0.975, df = df)

ci_lower <- coef_est - crit * se_est
ci_upper <- coef_est + crit * se_est

# Output results to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(run = 2, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print key result
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_lower, "to", ci_upper, "\n")