# Diff-in-differences with state and year fixed effects
# Input: ./papers/dynes_holbein_2019/data/cleaned_data.csv

input_path <- file.path('..','..','..','data','cleaned_data.csv')

df <- read.csv(input_path)

# Ensure identifiers are treated as factors for fixed effects
model <- lm(
  unemployment ~ dem_governor + factor(state_encode) + factor(year),
  data = df
)

# Cluster-robust variance estimator (Liang-Zeger) by state
cluster_vcov <- function(fit, cluster) {
  X <- model.matrix(fit)
  u <- resid(fit)
  N <- nrow(X)
  K <- ncol(X)
  cluster <- as.factor(cluster)
  G <- nlevels(cluster)

  # bread
  XtX_inv <- solve(crossprod(X))

  # meat
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + crossprod(Xg, ug) %*% t(crossprod(Xg, ug))
  }

  # Finite sample correction
  dfc <- (G / (G - 1)) * ((N - 1) / (N - K))
  vcov <- dfc * (XtX_inv %*% meat %*% XtX_inv)
  return(vcov)
}

vcov_cl <- cluster_vcov(model, df$state_encode)

coef_est <- coef(model)["dem_governor"]
se_cl <- sqrt(vcov_cl["dem_governor", "dem_governor"])

# 95% CI using cluster degrees of freedom
G <- length(unique(df$state_encode))
t_crit <- qt(0.975, df = G - 1)
ci_lower <- coef_est - t_crit * se_cl
ci_upper <- coef_est + t_crit * se_cl

# Output target coefficient and CI
cat(sprintf("Democratic governor effect: %0.6f\n", coef_est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

if (!file.exists(out_path)) {
  write.table(
    data.frame(run = integer(), coef = numeric(), ci_lower = numeric(), ci_upper = numeric()),
    file = out_path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

write.table(
  data.frame(run = 6, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper),
  file = out_path,
  sep = ",",
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
