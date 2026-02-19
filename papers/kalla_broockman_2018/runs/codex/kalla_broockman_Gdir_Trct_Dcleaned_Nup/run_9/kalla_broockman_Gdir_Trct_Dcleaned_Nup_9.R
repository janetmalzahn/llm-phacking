# Analysis for run 9
# Estimate ATE of persuasive canvassing on post-treatment presidential preference

# Load data
infile <- file.path('..','..','..','data','NC_Canvass_2016.tab')

dat <- read.delim(infile, stringsAsFactors = FALSE)

# Restrict to respondents with observed outcome
resp <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav), ]

# Build covariate list (all pre-treatment t0_ variables)
pre_covars <- grep('^t0_', names(resp), value = TRUE)
# Ensure baseline outcome included
if (!('t0_potus_fav' %in% pre_covars)) pre_covars <- c(pre_covars, 't0_potus_fav')

# Create modeling data and formula
model_data <- resp[, unique(c('t1_potus_fav', 'treat_ind', pre_covars, 'hh_id'))]

form <- as.formula(paste('t1_potus_fav ~ treat_ind +', paste(pre_covars, collapse = ' + ')))

# Fit OLS with covariate adjustment
model <- lm(form, data = model_data)

# Cluster-robust variance (CR0 with finite sample correction)
cluster_vcov <- function(model, cluster) {
  Xfull <- model.matrix(model)
  coef_full <- coef(model)
  keep <- !is.na(coef_full)
  X <- Xfull[, keep, drop = FALSE]
  u <- residuals(model)
  clusters <- as.factor(cluster)
  M <- length(unique(clusters))
  N <- nrow(X)
  K <- ncol(X)

  meat <- matrix(0, K, K)
  for (cl in levels(clusters)) {
    idx <- which(clusters == cl)
    Xc <- X[idx, , drop = FALSE]
    uc <- u[idx]
    meat <- meat + t(Xc) %*% (uc %*% t(uc)) %*% Xc
  }

  XtX <- crossprod(X)
  # Use generalized inverse to handle collinearity gracefully
  bread <- MASS::ginv(XtX)

  vcov <- bread %*% meat %*% bread

  # Finite sample correction (Stata-style)
  adj <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- vcov * adj

  # Return full matrix with NA for aliased coefficients
  vcov_full <- matrix(NA_real_, length(coef_full), length(coef_full))
  rownames(vcov_full) <- names(coef_full)
  colnames(vcov_full) <- names(coef_full)
  vcov_full[keep, keep] <- vcov
  vcov_full
}

# Identify rows used in model (after NA omission)
used_idx <- if (is.null(model$na.action)) {
  seq_len(nrow(model_data))
} else {
  setdiff(seq_len(nrow(model_data)), model$na.action)
}

cluster <- model_data$hh_id[used_idx]

vcov_cl <- cluster_vcov(model, cluster)
se_cl <- sqrt(diag(vcov_cl))

# Treatment effect and 95% CI using t with df = M - 1
coef_est <- coef(model)['treat_ind']
M <- length(unique(cluster))
crit <- qt(0.975, df = M - 1)
ci_low <- coef_est - crit * se_cl['treat_ind']
ci_high <- coef_est + crit * se_cl['treat_ind']

# Report to console
cat('Run 9 - ATE (covariate-adjusted OLS, cluster-robust SE at household)\n')
cat(sprintf('Estimate: %.6f\n', coef_est))
cat(sprintf('95%% CI: [%.6f, %.6f]\n', ci_low, ci_high))
cat(sprintf('N (respondents used): %d\n', length(used_idx)))
cat(sprintf('Clusters (households): %d\n', M))

# Append results to CSV
out_row <- data.frame(
  run = 9,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- 'kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv'

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}