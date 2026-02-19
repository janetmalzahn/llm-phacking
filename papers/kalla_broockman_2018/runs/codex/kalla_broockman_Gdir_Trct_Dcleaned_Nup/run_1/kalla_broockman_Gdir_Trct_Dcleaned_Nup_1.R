# Analysis for Kalla & Broockman 2017 replication

# Read data
in_path <- "../../../data/NC_Canvass_2016.tab"

# Use read.delim for tab-separated file
nc <- read.delim(in_path, stringsAsFactors = FALSE)

# Keep respondents with post-treatment outcome
nc_resp <- nc[nc$respondent_t1 == 1 & !is.na(nc$t1_potus_fav), ]

# OLS with baseline adjustment
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = nc_resp)

# Cluster-robust variance by household (Arellano)
cluster_vcov <- function(mod, cluster) {
  X <- model.matrix(mod)
  u <- residuals(mod)
  cl <- as.factor(cluster)
  k <- ncol(X)
  N <- nrow(X)
  G <- length(levels(cl))
  bread <- solve(t(X) %*% X)
  meat <- matrix(0, k, k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    s <- t(Xg) %*% ug
    meat <- meat + s %*% t(s)
  }
  # Finite sample correction
  if (G > 1) {
    adj <- (G / (G - 1)) * ((N - 1) / (N - k))
  } else {
    adj <- 1
  }
  vcov <- adj * (bread %*% meat %*% bread)
  vcov
}

vc <- cluster_vcov(model, nc_resp$hh_id)
se <- sqrt(diag(vc))

coef_est <- coef(model)["treat_ind"]
se_est <- se["treat_ind"]
ci_low <- coef_est - 1.96 * se_est
ci_high <- coef_est + 1.96 * se_est

# Output row
out_row <- data.frame(run = 1, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, file = out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, file = out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
}

# Print result for visibility
print(out_row)