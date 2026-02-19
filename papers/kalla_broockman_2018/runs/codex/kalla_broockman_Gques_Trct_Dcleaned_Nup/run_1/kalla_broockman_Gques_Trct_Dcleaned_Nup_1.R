# kalla_broockman_Gques_Trct_Dcleaned_Nup_1.R
# Estimate ATE of pro-Democratic canvassing on post-treatment candidate preferences

# Read data
in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

d <- read.delim(in_path)

# Keep respondents who completed follow-up
analysis <- subset(d, respondent_t1 == 1)

# Outcome and treatment
outcome <- "t1_potus_fav"
treat <- "treat_ind"

# Pre-treatment covariates: all t0_* plus age (age is pre-treatment)
t0_covs <- grep("^t0_", names(analysis), value = TRUE)

covs <- unique(c(t0_covs, "age"))

# Build formula
rhs <- c(treat, covs)
form <- as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))

# Fit ANCOVA model
fit <- lm(form, data = analysis)

# Cluster-robust variance (CR1) by household id
vcov_cluster <- function(model, cluster) {
  X_full <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- length(u)

  # Drop linearly dependent columns to avoid singularity
  qrX <- qr(X_full)
  keep <- qrX$pivot[seq_len(qrX$rank)]
  X <- X_full[, keep, drop = FALSE]
  K <- ncol(X)

  # Sum over clusters of (X' u)(X' u)'
  meat <- matrix(0, K, K)
  split_u <- split(u, cluster)
  split_X <- split(data.frame(X), cluster)

  for (g in levels(cluster)) {
    Xg <- as.matrix(split_X[[g]])
    ug <- matrix(split_u[[g]], ncol = 1)
    Xug <- t(Xg) %*% ug
    meat <- meat + Xug %*% t(Xug)
  }

  # CR1 small-sample adjustment
  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  bread <- solve(t(X) %*% X)
  vcov <- dfc * bread %*% meat %*% bread
  # Return vcov with names for kept columns
  colnames(vcov) <- colnames(X)
  rownames(vcov) <- colnames(X)
  vcov
}

vc <- vcov_cluster(fit, analysis$hh_id)

# Estimate and 95% CI using t distribution with clusters - 1 df
beta <- coef(fit)[treat]
se <- sqrt(vc[treat, treat])
cluster_df <- length(unique(analysis$hh_id)) - 1
crit <- qt(0.975, df = cluster_df)
ci_lower <- beta - crit * se
ci_upper <- beta + crit * se

# Print result
cat("Estimate (treat_ind):", beta, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_row <- data.frame(run = 1, estimate = beta, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = FALSE)
}
