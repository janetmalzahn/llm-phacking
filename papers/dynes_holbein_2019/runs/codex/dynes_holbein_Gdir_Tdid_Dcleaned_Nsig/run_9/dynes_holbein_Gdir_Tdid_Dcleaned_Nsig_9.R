# DID with state and year fixed effects for CSPPD data

input_path <- './papers/dynes_holbein_2019/data/cleaned_data.csv'

df <- read.csv(input_path)

# Ensure factors for fixed effects
fit <- lm(
  unemployment ~ dem_governor + factor(state_encode) + factor(year),
  data = df
)

# Cluster-robust variance by state (CR0 with small-sample correction)
X <- model.matrix(fit)
u <- resid(fit)
cluster <- df$state_encode
clusters <- unique(cluster)

k <- ncol(X)
meat <- matrix(0, k, k)
for (cl in clusters) {
  idx <- which(cluster == cl)
  Xg <- X[idx, , drop = FALSE]
  ug <- u[idx]
  meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
}

XtX_inv <- solve(t(X) %*% X)
vcov_cl <- XtX_inv %*% meat %*% XtX_inv

M <- length(clusters)
N <- nrow(X)
K <- ncol(X)
dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
vcov_cl <- dfc * vcov_cl

coefs <- coef(fit)
se <- sqrt(diag(vcov_cl))

beta <- unname(coefs['dem_governor'])
se_beta <- unname(se['dem_governor'])

# 95% CI using t distribution with cluster df
alpha <- 0.05
t_crit <- qt(1 - alpha / 2, df = M - 1)
ci_low <- beta - t_crit * se_beta
ci_high <- beta + t_crit * se_beta

# Print target coefficient and CI to console
cat('dem_governor coefficient:', beta, '\n')
cat('95% CI:', ci_low, ci_high, '\n')

# Append results to CSV
out_path <- 'dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv'
row_out <- data.frame(
  run = 9,
  estimate = beta,
  conf_low = ci_low,
  conf_high = ci_high
)

if (file.exists(out_path)) {
  write.table(row_out, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(row_out, out_path, row.names = FALSE)
}
