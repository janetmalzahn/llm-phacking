# R script to estimate ATE for NC canvass 2016

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"
d <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents with observed outcome
analysis <- d[d$respondent_t1 == 1 & !is.na(d$t1_potus_fav), ]

# Define covariates (pre-treatment)
all_t0 <- grep("^t0_", names(analysis), value = TRUE)
# Ensure baseline outcome included once
all_t0 <- setdiff(all_t0, "t0_potus_fav")

# Build formula
rhs <- c("treat_ind", "t0_potus_fav", all_t0)
form <- as.formula(paste("t1_potus_fav ~", paste(rhs, collapse = " + ")))

# Restrict to complete cases for model variables and clustering id
model_vars <- unique(c("t1_potus_fav", rhs, "hh_id"))
analysis_cc <- analysis[complete.cases(analysis[, model_vars]), ]

# Fit OLS
fit <- lm(form, data = analysis_cc)

# Cluster-robust (CR1) variance estimator that handles rank deficiency
cluster_vcov <- function(model, cluster) {
  X_full <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- nrow(X_full)

  # Drop aliased columns using QR pivoting
  qrX <- qr(X_full)
  keep <- qrX$pivot[seq_len(qrX$rank)]
  X <- X_full[, keep, drop = FALSE]
  K <- ncol(X)

  meat <- matrix(0, K, K)
  for (cl in levels(cluster)) {
    idx <- cluster == cl
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    xg_ug <- t(Xg) %*% ug
    meat <- meat + xg_ug %*% t(xg_ug)
  }

  bread <- solve(t(X) %*% X)
  adj <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- adj * bread %*% meat %*% bread
  list(vcov = vcov, keep = keep, colnames_full = colnames(X_full))
}

vcov_obj <- cluster_vcov(fit, analysis_cc$hh_id)
vcov_cr1 <- vcov_obj$vcov
keep_cols <- vcov_obj$keep
keep_names <- vcov_obj$colnames_full[keep_cols]

# Align coefficients to kept columns
coef_full <- coef(fit)
coef_keep <- coef_full[keep_names]

# Extract treatment effect and CI
if (!("treat_ind" %in% keep_names)) {
  stop("treat_ind was dropped due to collinearity; cannot estimate treatment effect.")
}

coef_est <- coef_keep["treat_ind"]
se_est <- sqrt(vcov_cr1["treat_ind", "treat_ind"])

# Use t critical value with clusters - 1 df
M <- length(unique(analysis_cc$hh_id))
df <- M - 1
crit <- qt(0.975, df = df)
ci_low <- coef_est - crit * se_est
ci_high <- coef_est + crit * se_est

# Report
cat("Treatment effect (ATE, covariate-adjusted OLS with cluster-robust SEs):\n")
cat(sprintf("Estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))
cat(sprintf("N (analysis): %d\n", nrow(analysis_cc)))
cat(sprintf("Clusters (hh_id): %d\n", M))

# Append results
out_row <- data.frame(
  run = 4,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
