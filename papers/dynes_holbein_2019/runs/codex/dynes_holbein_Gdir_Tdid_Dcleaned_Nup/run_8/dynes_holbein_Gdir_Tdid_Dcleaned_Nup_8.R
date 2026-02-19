# DiD with state and year fixed effects

data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(data_path)

# Ensure types
df2 <- df
df2$state_encode <- as.factor(df2$state_encode)
df2$year <- as.factor(df2$year)

# Two-way FE model
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df2)

# Cluster-robust variance by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  clusters <- as.factor(cluster)
  M <- length(levels(clusters))
  N <- length(u)
  K <- ncol(X)

  meat <- matrix(0, K, K)
  for (g in levels(clusters)) {
    idx <- which(clusters == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Xu <- t(Xg) %*% ug
    meat <- meat + Xu %*% t(Xu)
  }

  bread <- solve(t(X) %*% X)
  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- dfc * (bread %*% meat %*% bread)
  vcov
}

vc <- cluster_vcov(model, df2$state_encode)

coef_est <- coef(model)["dem_governor"]
se_est <- sqrt(vc["dem_governor", "dem_governor"])

df_cluster <- length(levels(df2$state_encode)) - 1
t_crit <- qt(0.975, df = df_cluster)

ci_lower <- coef_est - t_crit * se_est
ci_upper <- coef_est + t_crit * se_est

# Output to CSV
out_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 8, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file) && file.info(out_file)$size > 0) {
  write.table(row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", col.names = TRUE, row.names = FALSE, append = FALSE)
}

# Print key results
cat("dem_governor coef:", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
