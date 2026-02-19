# Difference-in-differences with state and year fixed effects

# Read data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure factors for fixed effects
# (state_encode and year are identifiers)
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Cluster-robust variance estimator by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  # bread
  XtX_inv <- solve(crossprod(X))
  # meat
  clusters <- levels(cluster)
  k <- ncol(X)
  M <- matrix(0, nrow = k, ncol = k)
  for (cl in clusters) {
    idx <- which(cluster == cl)
    Xc <- X[idx, , drop = FALSE]
    uc <- u[idx]
    M <- M + crossprod(Xc, uc) %*% t(crossprod(Xc, uc))
  }
  # finite sample correction
  G <- length(clusters)
  N <- nrow(X)
  dfc <- (G / (G - 1)) * ((N - 1) / (N - k))
  V <- dfc * XtX_inv %*% M %*% XtX_inv
  V
}

vcov_cl <- cluster_vcov(model, df$state_encode)

# Extract coefficient and robust SE
coef_name <- "dem_governor"
coef_est <- coef(model)[coef_name]
se_robust <- sqrt(diag(vcov_cl))[coef_name]

# 95% CI (normal approximation)
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_lower <- coef_est - z * se_robust
ci_upper <- coef_est + z * se_robust

# Print target coefficient and CI
cat(sprintf("Coefficient on dem_governor: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
row_to_append <- data.frame(run = 1, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
write.table(row_to_append, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
