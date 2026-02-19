# Analysis script for run 5

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"
df <- read.delim(infile, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# Keep follow-up respondents with observed outcome and treatment
analysis <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav) & !is.na(df$treat_ind), ]

# Use ANCOVA with baseline outcome for precision
# Cluster-robust SEs by household (hh_id)

cluster_robust_se <- function(model, cluster) {
  # CR1 cluster-robust variance estimator
  X <- model.matrix(model)
  u <- residuals(model)
  clusters <- as.factor(cluster)
  G <- nlevels(clusters)
  N <- length(u)
  K <- ncol(X)

  # Meat
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in levels(clusters)) {
    idx <- which(clusters == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }

  # Bread
  bread <- solve(t(X) %*% X)

  # Finite-sample correction (CR1)
  dfc <- (G / (G - 1)) * ((N - 1) / (N - K))
  vcov_cr1 <- dfc * bread %*% meat %*% bread

  list(vcov = vcov_cr1, G = G, N = N, K = K)
}

# Fit model
analysis$hh_id <- as.factor(analysis$hh_id)
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)

cr <- cluster_robust_se(model, analysis$hh_id)
coef_est <- coef(model)["treat_ind"]
se_est <- sqrt(diag(cr$vcov))["treat_ind"]

df_t <- cr$G - 1
alpha <- 0.05
tcrit <- qt(1 - alpha/2, df = df_t)
ci_low <- coef_est - tcrit * se_est
ci_high <- coef_est + tcrit * se_est

# Output results
cat("Run 5: ANCOVA with baseline outcome, cluster-robust SEs by household\n")
cat(sprintf("N (respondents): %d\n", nrow(analysis)))
cat(sprintf("Clusters (households): %d\n", cr$G))
cat(sprintf("ATE (treat_ind): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append to CSV
out_row <- data.frame(run = 5, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
