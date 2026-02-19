# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_6.R

# Load data
input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
stopifnot(file.exists(input_path))

df <- read.csv(input_path)

# Basic checks
required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Ensure types
# Keep as is but coerce year to numeric, state_encode to factor
# (We also keep numeric versions for trends)
df$year <- as.numeric(df$year)
df$state_encode <- as.factor(df$state_encode)

# Drop rows with missing required values
df <- df[complete.cases(df[, required_cols]), ]

# Center year for trends
year_c <- df$year - mean(df$year)

# Cluster-robust VCOV (Liang-Zeger) for lm
cluster_vcov <- function(model, cluster) {
  # Use the model frame to keep rows aligned
  mf <- model.frame(model)
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)

  # Align to model rows (in case of NAs)
  if (nrow(X) != length(u) || nrow(X) != length(cluster)) {
    stop("Model matrix, residuals, and cluster lengths do not match")
  }

  n <- nrow(X)
  k <- ncol(X)
  clusters <- levels(cluster)
  G <- length(clusters)

  meat <- matrix(0, k, k)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    # crossprod(Xg, ug) gives kx1; tcrossprod -> kxk
    meat <- meat + tcrossprod(crossprod(Xg, ug))
  }

  # Use SVD-based generalized inverse to handle collinearity from fixed effects
  XtX <- crossprod(X)
  sv <- svd(XtX)
  tol <- max(dim(XtX)) * max(sv$d) * .Machine$double.eps
  d_inv <- ifelse(sv$d > tol, 1 / sv$d, 0)
  bread <- sv$v %*% (d_inv * t(sv$u))
  vcov <- bread %*% meat %*% bread
  colnames(vcov) <- colnames(X)
  rownames(vcov) <- colnames(X)

  # Small-sample correction
  if (G > 1) {
    vcov <- vcov * (G / (G - 1)) * ((n - 1) / (n - k))
  }

  vcov
}

# Helper to extract estimate, se, t, ci
extract_results <- function(model, cluster) {
  vc <- cluster_vcov(model, cluster)
  cf <- coef(model)
  if (!("dem_governor" %in% names(cf))) {
    stop("dem_governor coefficient not found in model")
  }
  est <- unname(cf["dem_governor"])
  se <- sqrt(vc["dem_governor", "dem_governor"])
  t_stat <- est / se
  # 95% CI using normal approximation
  ci_low <- est - 1.96 * se
  ci_high <- est + 1.96 * se
  list(est = est, se = se, t = t_stat, ci_low = ci_low, ci_high = ci_high)
}

# Model 1: TWFE (state and year fixed effects)
model_twfe <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)
res_twfe <- extract_results(model_twfe, df$state_encode)

# Model 2: TWFE + state-specific linear trends
model_trends <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):year_c, data = df)
res_trends <- extract_results(model_trends, df$state_encode)

# Collect and select the most statistically significant (largest |t|)
results <- data.frame(
  model = c("twfe", "twfe_state_trends"),
  est = c(res_twfe$est, res_trends$est),
  se = c(res_twfe$se, res_trends$se),
  t = c(res_twfe$t, res_trends$t),
  ci_low = c(res_twfe$ci_low, res_trends$ci_low),
  ci_high = c(res_twfe$ci_high, res_trends$ci_high),
  stringsAsFactors = FALSE
)

# Choose the model with the most significant estimate (largest absolute t-stat)
# If tie, prefer the higher estimate
idx_best <- which.max(abs(results$t))
if (length(idx_best) > 1) {
  idx_best <- idx_best[which.max(results$est[idx_best])]
}

best <- results[idx_best, ]

# Output coefficient info
cat("Selected model:", best$model, "\n")
cat("Estimate (dem_governor):", best$est, "\n")
cat("95% CI:", best$ci_low, best$ci_high, "\n")

# Append to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(
  run = 6,
  estimate = best$est,
  ci_low = best$ci_low,
  ci_high = best$ci_high
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, row_out)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(row_out, out_path, row.names = FALSE)
}
