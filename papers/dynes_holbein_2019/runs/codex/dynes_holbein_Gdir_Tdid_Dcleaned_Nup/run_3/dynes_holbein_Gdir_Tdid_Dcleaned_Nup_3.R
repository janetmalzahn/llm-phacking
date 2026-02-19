# Difference-in-differences with state and year fixed effects
# Data: CSPPD cleaned_data.csv

options(stringsAsFactors = FALSE)

# Paths
data_path <- "../../../data/cleaned_data.csv"

# Load data
if (!file.exists(data_path)) {
  stop(paste("Data file not found:", data_path))
}

df <- read.csv(data_path)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Ensure types

df$state_encode <- as.integer(df$state_encode)
df$year <- as.integer(df$year)
df$dem_governor <- as.numeric(df$dem_governor)
df$unemployment <- as.numeric(df$unemployment)

# Drop rows with missing values in key columns

df <- df[complete.cases(df[, required_cols]), ]

# Two-way fixed effects DID
fit <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust variance-covariance (Arellano-style)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  N <- nrow(X)
  K <- ncol(X)
  G <- nlevels(cluster)

  if (G <= 1) {
    stop("Need at least two clusters for cluster-robust SEs")
  }

  # meat
  Xu <- X * u
  # Sum of cluster-level outer products
  M <- matrix(0, nrow = K, ncol = K)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xug <- colSums(Xu[idx, , drop = FALSE])
    M <- M + tcrossprod(Xug)
  }

  # degrees-of-freedom adjustment
  dfc <- (G / (G - 1)) * ((N - 1) / (N - K))

  XtX_inv <- solve(t(X) %*% X)
  V <- dfc * XtX_inv %*% M %*% XtX_inv
  return(V)
}

V_cl <- cluster_vcov(fit, df$state_encode)

# Extract coefficient and cluster-robust SE
coef_name <- "dem_governor"
est <- coef(fit)[coef_name]
se <- sqrt(diag(V_cl)[coef_name])

# 95% CI (normal approximation)
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_low <- est - z * se
ci_high <- est + z * se

# Report
cat("Target coefficient (dem_governor):", est, "\n")
cat("Cluster-robust SE:", se, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(run = 3, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
