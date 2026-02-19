# Difference-in-differences with state and year fixed effects

input_path <- file.path("..", "..", "..", "data", "cleaned_data.csv")

d <- read.csv(input_path)

d <- d[complete.cases(d[, c("state_encode", "year", "dem_governor", "unemployment")]), ]

d$state_encode <- as.factor(d$state_encode)

d$year <- as.factor(d$year)

model <- lm(unemployment ~ dem_governor + state_encode + year, data = d)

# Cluster-robust variance-covariance matrix by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  clusters <- levels(cluster)
  G <- length(clusters)
  N <- nrow(X)
  K <- ncol(X)
  XtX_inv <- solve(crossprod(X))
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- matrix(u[idx], ncol = 1)
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  # Finite sample correction
  dfc <- (G / (G - 1)) * ((N - 1) / (N - K))
  vcov <- dfc * (XtX_inv %*% meat %*% XtX_inv)
  vcov
}

vcov_cl <- cluster_vcov(model, d$state_encode)

coef_est <- coef(model)["dem_governor"]
se_est <- sqrt(vcov_cl["dem_governor", "dem_governor"])

G <- length(levels(d$state_encode))
df <- G - 1
alpha <- 0.05
crit <- qt(1 - alpha / 2, df = df)

ci_low <- coef_est - crit * se_est
ci_high <- coef_est + crit * se_est

print(list(coef = coef_est, ci_low = ci_low, ci_high = ci_high))

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nno_coeff.csv"

out_row <- data.frame(
  run = 9,
  coef = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
