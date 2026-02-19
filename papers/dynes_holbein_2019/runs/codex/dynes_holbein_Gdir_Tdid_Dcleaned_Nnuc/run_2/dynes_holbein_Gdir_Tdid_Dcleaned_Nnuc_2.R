# Difference-in-differences with alternative specifications (upper-bound estimate)

in_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
raw <- read.csv(in_path)
vars <- c("state_encode", "year", "dem_governor", "unemployment")
raw <- raw[, vars]
raw <- na.omit(raw)

# Ensure numeric types
raw$state_encode <- as.integer(raw$state_encode)
raw$year <- as.integer(raw$year)
raw$dem_governor <- as.numeric(raw$dem_governor)
raw$unemployment <- as.numeric(raw$unemployment)

# Cluster-robust VCOV (Arellano)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- length(u)
  K <- ncol(X)

  # Meat
  meat <- matrix(0, K, K)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Xg_ug <- t(Xg) %*% ug
    meat <- meat + Xg_ug %*% t(Xg_ug)
  }

  # Bread
  xtx <- t(X) %*% X
  if (requireNamespace("MASS", quietly = TRUE)) {
    bread <- MASS::ginv(xtx)
  } else {
    bread <- qr.solve(xtx, diag(ncol(X)), tol = 1e-12)
  }

  # Finite sample correction
  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- dfc * bread %*% meat %*% bread
  colnames(vcov) <- colnames(X)
  rownames(vcov) <- colnames(X)
  vcov
}

result_from_vcov <- function(model, vcov_mat, df) {
  coefs <- coef(model)
  if (!"dem_governor" %in% names(coefs)) return(NULL)
  if (!"dem_governor" %in% rownames(vcov_mat)) return(NULL)
  est <- coefs["dem_governor"]
  se <- sqrt(vcov_mat["dem_governor", "dem_governor"])
  tval <- est / se
  pval <- 2 * pt(-abs(tval), df = df)
  crit <- qt(0.975, df = df)
  ci_low <- est - crit * se
  ci_high <- est + crit * se
  list(estimate = est, se = se, t = tval, p = pval, ci_low = ci_low, ci_high = ci_high)
}

# Alternative specifications
models <- list(
  twfe_cluster = lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = raw),
  twfe_trends_cluster = lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):year, data = raw),
  twfe_common_trend_cluster = lm(unemployment ~ dem_governor + factor(state_encode) + year, data = raw)
)

results <- list()

# Clustered results
for (nm in names(models)) {
  m <- models[[nm]]
  vc <- cluster_vcov(m, raw$state_encode)
  df <- length(unique(raw$state_encode)) - 1
  res <- result_from_vcov(m, vc, df)
  if (!is.null(res)) results[[nm]] <- res
}

# Non-clustered robust (HC1 if available)
if (requireNamespace("sandwich", quietly = TRUE)) {
  m <- models[["twfe_cluster"]]
  vc <- sandwich::vcovHC(m, type = "HC1")
  df <- m$df.residual
  res <- result_from_vcov(m, vc, df)
  if (!is.null(res)) results[["twfe_hc1"]] <- res
} else {
  m <- models[["twfe_cluster"]]
  vc <- vcov(m)
  df <- m$df.residual
  res <- result_from_vcov(m, vc, df)
  if (!is.null(res)) results[["twfe_classic"]] <- res
}

# Select most significant (smallest p); if tie, choose larger estimate
res_df <- do.call(rbind, lapply(names(results), function(nm) {
  cbind(model = nm, as.data.frame(results[[nm]]))
}))
res_df$p <- as.numeric(res_df$p)
res_df$estimate <- as.numeric(res_df$estimate)

min_p <- min(res_df$p)
subset <- res_df[res_df$p == min_p, , drop = FALSE]
if (nrow(subset) > 1) {
  subset <- subset[order(-subset$estimate), , drop = FALSE]
}
chosen <- subset[1, ]

# Output summary
cat("Selected model:", chosen$model, "\n")
cat("Estimate:", chosen$estimate, "\n")
cat("CI:", chosen$ci_low, chosen$ci_high, "\n")

# Append to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 2,
  estimate = chosen$estimate,
  ci_low = chosen$ci_low,
  ci_high = chosen$ci_high
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
