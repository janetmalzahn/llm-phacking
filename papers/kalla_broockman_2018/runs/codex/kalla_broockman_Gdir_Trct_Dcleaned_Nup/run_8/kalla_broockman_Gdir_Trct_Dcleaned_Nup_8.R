# kalla_broockman_Gdir_Trct_Dcleaned_Nup_8.R
# Estimate ATE of pro-Democratic canvassing on post-treatment candidate preference

rm(list = ls())

# Paths
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Load data
Dat <- read.delim(input_path, sep = "\t", stringsAsFactors = FALSE)

# Restrict to respondents to follow-up survey
Dat <- Dat[Dat$respondent_t1 == 1, ]

# Keep complete cases for treatment, outcome, and pre-treatment outcome
Dat <- Dat[!is.na(Dat$treat_ind) & !is.na(Dat$t1_potus_fav) & !is.na(Dat$t0_potus_fav), ]

# Outcome model (ANCOVA): post-treatment preference on treatment + pre-treatment preference
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = Dat)

# Cluster-robust variance by household (hh_id)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  n <- nrow(X)
  k <- ncol(X)

  cl <- as.factor(cluster)
  G <- nlevels(cl)
  if (G < 2) stop("Not enough clusters for cluster-robust SEs")

  # Meat of the sandwich
  meat <- matrix(0, ncol = k, nrow = k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }

  # Bread
  bread <- solve(t(X) %*% X)

  # Finite-sample correction (CR1)
  dfc <- (G / (G - 1)) * ((n - 1) / (n - k))
  vcovCR <- dfc * (bread %*% meat %*% bread)
  vcovCR
}

vc <- cluster_vcov(fit, Dat$hh_id)

# Extract treatment effect and CI (t distribution with clusters-1 df)
coef_est <- coef(fit)["treat_ind"]
se_est <- sqrt(diag(vc))["treat_ind"]
clusters <- length(unique(Dat$hh_id))
alpha <- 0.05
t_crit <- qt(1 - alpha/2, df = clusters - 1)
ci_lower <- coef_est - t_crit * se_est
ci_upper <- coef_est + t_crit * se_est

# Output to CSV (append row)
output_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(
  run = 8,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(output_file)) {
  write.table(new_row, file = output_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, file = output_file, sep = ",", row.names = FALSE,
              col.names = TRUE, append = FALSE)
}

# Print summary for logging
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("Cluster-robust SE:", se_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
cat("Clusters:", clusters, "\n")