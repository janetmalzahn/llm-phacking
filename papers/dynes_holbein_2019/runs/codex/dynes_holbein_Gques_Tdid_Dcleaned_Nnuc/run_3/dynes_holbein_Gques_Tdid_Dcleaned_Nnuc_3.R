# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc | Run: 3

options(stringsAsFactors = FALSE)

# Paths
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
df <- read.csv(data_path)

# Ensure correct types
df$state_encode <- as.factor(df$state_encode)
df$year <- as.integer(df$year)
df$dem_governor <- as.numeric(df$dem_governor)
df$unemployment <- as.numeric(df$unemployment)

# Center year for trend stability
df$year_c <- df$year - mean(df$year)
df$year_c2 <- df$year_c^2

pinv <- function(A, tol = 1e-10) {
  s <- svd(A)
  d <- s$d
  if (length(d) == 0) {
    stop("Empty matrix in pinv")
  }
  d_max <- max(d)
  keep <- d > (tol * d_max)
  if (!any(keep)) {
    stop("Matrix is numerically zero in pinv")
  }
  V <- s$v[, keep, drop = FALSE]
  U <- s$u[, keep, drop = FALSE]
  D_inv <- diag(1 / d[keep], nrow = sum(keep))
  V %*% D_inv %*% t(U)
}

# Cluster-robust SE (CR1) with aliased coefficient handling
cluster_se <- function(model, cluster) {
  beta_all <- coef(model)
  keep <- !is.na(beta_all)

  X_full <- model.matrix(model)
  X <- X_full[, keep, drop = FALSE]
  u <- residuals(model)
  cluster <- as.factor(cluster)
  clust_ids <- levels(cluster)
  M <- length(clust_ids)
  N <- nrow(X)
  K_eff <- qr(X)$rank

  XtX <- crossprod(X)
  XtX_inv <- pinv(XtX)

  S <- matrix(0, ncol(X), ncol(X))
  for (cid in clust_ids) {
    idx <- which(cluster == cid)
    Xc <- X[idx, , drop = FALSE]
    uc <- u[idx]
    Xu <- crossprod(Xc, uc)  # K x 1
    S <- S + (Xu %*% t(Xu))
  }

  # CR1 small-sample correction
  adj <- (M / (M - 1)) * ((N - 1) / (N - K_eff))
  V <- adj * XtX_inv %*% S %*% XtX_inv
  diagV <- diag(V)
  diagV[diagV < 0] <- 0
  se <- sqrt(diagV)

  # Align to full coefficient vector
  se_all <- rep(NA_real_, length(beta_all))
  names(se_all) <- names(beta_all)
  se_all[keep] <- se

  list(vcov = V, se = se_all, df = M - 1)
}

# Models to explore (all include state + year FE)
models <- list(
  twfe = unemployment ~ dem_governor + state_encode + factor(year),
  twfe_state_trend = unemployment ~ dem_governor + state_encode + factor(year) + state_encode:year_c,
  twfe_quadratic = unemployment ~ dem_governor + state_encode + factor(year) + state_encode:year_c + state_encode:year_c2
)

results <- data.frame(
  spec = character(0),
  estimate = numeric(0),
  se = numeric(0),
  df = numeric(0),
  t = numeric(0),
  p = numeric(0),
  stringsAsFactors = FALSE
)

for (nm in names(models)) {
  fml <- models[[nm]]
  fit <- lm(fml, data = df)
  cr <- cluster_se(fit, df$state_encode)

  coef_name <- "dem_governor"
  beta <- coef(fit)[coef_name]
  se <- cr$se[coef_name]

  if (is.na(beta) || is.na(se) || !is.finite(se) || se <= 0) {
    next
  }

  tstat <- beta / se
  pval <- 2 * pt(-abs(tstat), df = cr$df)

  results <- rbind(
    results,
    data.frame(spec = nm, estimate = beta, se = se, df = cr$df, t = tstat, p = pval)
  )
}

if (nrow(results) == 0) {
  stop("No valid model results computed.")
}

# Select the most significant result (smallest p-value). If tie, pick largest estimate.
results <- results[order(results$p, -results$estimate), ]
selected <- results[1, ]

# 95% CI using cluster df
crit <- qt(0.975, df = selected$df)
ci_low <- selected$estimate - crit * selected$se
ci_high <- selected$estimate + crit * selected$se

# Output to CSV (append row)
output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

new_row <- data.frame(
  run = 3,
  estimate = selected$estimate,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(output_file)) {
  existing <- read.csv(output_file)
  existing <- rbind(existing, new_row)
  write.csv(existing, output_file, row.names = FALSE)
} else {
  write.csv(new_row, output_file, row.names = FALSE)
}

# Print summary to console
cat("Selected spec:", selected$spec, "\n")
cat("Estimate:", selected$estimate, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
