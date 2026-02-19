# kalla_broockman_Gdir_Trct_Dcleaned_Nup_2.R

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"

df <- read.delim(infile, stringsAsFactors = FALSE, sep = "\t", header = TRUE)

# Keep respondents with follow-up outcome observed
analysis <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]

# Covariate adjustment with baseline outcome for precision
# Model: post-treatment outcome on treatment + baseline outcome
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)

# Cluster-robust variance estimator (CR1) by household
cluster_var <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  dfc <- length(unique(cluster))
  N <- nrow(X)
  K <- ncol(X)

  # Meat
  meat <- matrix(0, K, K)
  for (cl in unique(cluster)) {
    idx <- which(cluster == cl)
    Xc <- X[idx, , drop = FALSE]
    uc <- u[idx]
    meat <- meat + t(Xc) %*% (uc %*% t(uc)) %*% Xc
  }

  bread <- solve(t(X) %*% X)

  # CR1 finite sample correction
  scale <- (dfc / (dfc - 1)) * ((N - 1) / (N - K))

  vcovCR1 <- scale * bread %*% meat %*% bread
  return(vcovCR1)
}

cluster <- analysis$hh_id
vcov_cr <- cluster_var(model, cluster)

coef_est <- coef(model)["treat_ind"]
se_cr <- sqrt(diag(vcov_cr))["treat_ind"]

# 95% CI using normal approximation
ci_low <- coef_est - 1.96 * se_cr
ci_high <- coef_est + 1.96 * se_cr

# Output
cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_csv <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

row <- data.frame(
  run = 2,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
