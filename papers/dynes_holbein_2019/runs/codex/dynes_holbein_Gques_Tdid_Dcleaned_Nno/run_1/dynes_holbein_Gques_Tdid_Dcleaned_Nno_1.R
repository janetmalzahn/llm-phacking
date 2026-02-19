# Difference-in-differences with state and year fixed effects

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data

df <- read.csv(input_path)

# Ensure identifiers are treated as factors for fixed effects

df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Fit two-way fixed effects model

model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Cluster-robust (state) variance estimator

cluster_var <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  N <- nrow(X)
  k <- ncol(X)
  cluster <- as.factor(cluster)
  clusters <- levels(cluster)
  G <- length(clusters)

  XtX_inv <- solve(t(X) %*% X)
  meat <- matrix(0, nrow = k, ncol = k)

  for (cl in clusters) {
    idx <- which(cluster == cl)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    tmp <- t(Xg) %*% ug
    meat <- meat + tmp %*% t(tmp)
  }

  # Finite sample correction (clustered)
  adj <- (G / (G - 1)) * ((N - 1) / (N - k))
  V <- adj * (XtX_inv %*% meat %*% XtX_inv)
  V
}

V_cl <- cluster_var(model, df$state_encode)
se_cl <- sqrt(diag(V_cl))

coef_est <- coef(model)["dem_governor"]
se_est <- se_cl["dem_governor"]

# 95% CI
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_lower <- coef_est - z * se_est
ci_upper <- coef_est + z * se_est

# Output: append to CSV

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

row <- data.frame(
  id = 1,
  estimate = coef_est,
  conf_low = ci_lower,
  conf_high = ci_upper
)

if (file.exists(out_path)) {
  write.table(row, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE)
}

# Print estimate and CI

cat("Estimate (dem_governor):", coef_est, "\n")
cat("95% CI:", ci_lower, "to", ci_upper, "\n")
