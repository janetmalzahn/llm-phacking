# DiD with state and year fixed effects

# Load data
in_path <- file.path("..", "..", "..", "data", "cleaned_data.csv")
df <- read.csv(in_path)

# Ensure expected columns
needed <- c("state_encode", "year", "dem_governor", "unemployment")
missing <- setdiff(needed, names(df))
if (length(missing) > 0) {
  stop(paste("Missing columns:", paste(missing, collapse = ", ")))
}

# Fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust VCOV (by state)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  if (is.null(dim(X))) X <- as.matrix(X)
  N <- nrow(X)
  K <- ncol(X)
  cl <- as.factor(cluster)
  G <- length(levels(cl))
  bread <- solve(t(X) %*% X)

  # meat
  meat <- matrix(0, K, K)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    score_g <- t(Xg) %*% ug
    meat <- meat + score_g %*% t(score_g)
  }

  # finite sample correction
  scale <- (G / (G - 1)) * ((N - 1) / (N - K))
  vcov <- scale * (bread %*% meat %*% bread)
  return(vcov)
}

vcov_cl <- cluster_vcov(model, df$state_encode)

# Extract coefficient, SE, and CI for dem_governor
coef_name <- "dem_governor"
beta <- coef(model)[coef_name]
se <- sqrt(vcov_cl[coef_name, coef_name])
G <- length(unique(df$state_encode))
# Use t critical with df = G - 1
alpha <- 0.05
tcrit <- qt(1 - alpha / 2, df = G - 1)
ci_low <- beta - tcrit * se
ci_high <- beta + tcrit * se

# Report to console
cat(sprintf("Estimate (dem_governor): %0.6f\n", beta))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_low, ci_high))

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 9, estimate = beta, ci_low = ci_low, ci_high = ci_high)

if (!file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
