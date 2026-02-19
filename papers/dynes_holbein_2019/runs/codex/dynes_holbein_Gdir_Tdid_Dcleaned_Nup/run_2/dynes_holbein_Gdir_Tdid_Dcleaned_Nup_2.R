# DiD with state and year fixed effects, clustered SE by state

# Load data
base_path <- './papers/dynes_holbein_2019/data'
file_path <- file.path(base_path, 'cleaned_data.csv')

df <- read.csv(file_path)

# Ensure types
if (!('state_encode' %in% names(df))) stop('state_encode not found')
if (!('year' %in% names(df))) stop('year not found')
if (!('dem_governor' %in% names(df))) stop('dem_governor not found')
if (!('unemployment' %in% names(df))) stop('unemployment not found')

df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Cluster-robust variance by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  N <- nrow(X)
  K <- ncol(X)
  G <- nlevels(cluster)
  if (G <= 1) stop('Not enough clusters for clustered SE')

  meat <- matrix(0, K, K)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }

  bread <- solve(t(X) %*% X)
  vcov <- bread %*% meat %*% bread
  # Finite sample correction
  vcov <- vcov * (G / (G - 1)) * ((N - 1) / (N - K))
  vcov
}

vcov_cl <- cluster_vcov(model, df$state_encode)
coef_name <- 'dem_governor'

est <- coef(model)[coef_name]
var_est <- as.numeric(vcov_cl[coef_name, coef_name])
if (var_est < 0) stop('Negative variance estimate for dem_governor')
se <- sqrt(var_est)

# 95% CI using t distribution with G-1 degrees of freedom
G <- nlevels(as.factor(df$state_encode))
crit <- qt(0.975, df = G - 1)
ci_low <- est - crit * se
ci_high <- est + crit * se

# Print results
cat('Coefficient (dem_governor):', est, '\n')
cat('95% CI:', ci_low, ci_high, '\n')

# Append results to CSV
out_file <- 'dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv'
row <- data.frame(run = 2, estimate = est, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_file)) {
  existing <- read.csv(out_file, header = FALSE)
  if (ncol(existing) >= 1) {
    existing <- existing[existing[[1]] != 2, , drop = FALSE]
  }
  out <- rbind(existing, row)
  write.table(out, out_file, sep = ',', row.names = FALSE, col.names = FALSE, append = FALSE)
} else {
  write.table(row, out_file, sep = ',', row.names = FALSE, col.names = FALSE, append = FALSE)
}
