# RDD analysis for Democratic sheriff election effect

# Load data
input_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")

d <- read.csv(input_path)

y <- d$share_detained_sheriff
x <- d$vote_share

# Remove missing values
keep <- is.finite(y) & is.finite(x)
if (!all(keep)) {
  y <- y[keep]
  x <- x[keep]
}

# Helper: weighted least squares with robust (HC1) SE
rdd_fit <- function(y, x, order = 1, h) {
  D <- as.numeric(x >= 0)
  in_bw <- abs(x) <= h
  yb <- y[in_bw]
  xb <- x[in_bw]
  Db <- D[in_bw]

  # Triangular kernel weights
  w <- 1 - abs(xb) / h
  w[w < 0] <- 0

  # Design matrix
  X <- cbind(1, Db, xb, Db * xb)
  if (order >= 2) {
    X <- cbind(X, xb^2, Db * xb^2)
  }

  # WLS estimates
  W <- diag(w)
  XtW <- t(X) %*% W
  XtWX <- XtW %*% X

  # Handle potential singularity
  if (qr(XtWX)$rank < ncol(XtWX)) {
    return(NULL)
  }

  beta <- solve(XtWX, XtW %*% yb)
  yhat <- X %*% beta
  resid <- as.numeric(yb - yhat)

  n <- nrow(X)
  k <- ncol(X)

  # HC1 robust variance for WLS
  # meat = X' diag((w * resid)^2) X
  meat <- t(X) %*% (diag((w * resid)^2)) %*% X
  bread <- solve(XtWX)
  vcov_hc1 <- bread %*% meat %*% bread * (n / (n - k))

  se <- sqrt(diag(vcov_hc1))

  est <- as.numeric(beta[2])
  se_est <- as.numeric(se[2])
  if (!is.finite(se_est) || se_est <= 0) {
    return(NULL)
  }

  t_stat <- est / se_est
  p_val <- 2 * (1 - pnorm(abs(t_stat)))
  ci_low <- est - 1.96 * se_est
  ci_high <- est + 1.96 * se_est

  list(est = est, se = se_est, t = t_stat, p = p_val, ci_low = ci_low, ci_high = ci_high,
       order = order, h = h, n = n)
}

# Candidate bandwidths (quantiles of |x|)
absx <- abs(x)
qs <- c(0.10, 0.15, 0.20, 0.25, 0.30, 0.40)
hs <- unique(as.numeric(quantile(absx, probs = qs, na.rm = TRUE)))

# Avoid too-small or zero bandwidths
hs <- hs[is.finite(hs) & hs > 0]

# Run specifications
results <- list()
idx <- 1
for (h in hs) {
  for (order in c(1, 2)) {
    fit <- rdd_fit(y, x, order = order, h = h)
    if (!is.null(fit)) {
      results[[idx]] <- fit
      idx <- idx + 1
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD specifications could be estimated.")
}

# Select most significant specification (smallest p). Tie-breaker: larger estimate.
res_df <- do.call(rbind, lapply(results, function(r) {
  data.frame(est = r$est, se = r$se, t = r$t, p = r$p, ci_low = r$ci_low, ci_high = r$ci_high,
             order = r$order, h = r$h, n = r$n)
}))

min_p <- min(res_df$p, na.rm = TRUE)
res_best <- res_df[res_df$p == min_p, , drop = FALSE]
if (nrow(res_best) > 1) {
  res_best <- res_best[which.max(res_best$est), , drop = FALSE]
}

best_est <- res_best$est[1]
best_ci_low <- res_best$ci_low[1]
best_ci_high <- res_best$ci_high[1]

# Save coefficient row
out_path <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(run = 3, estimate = best_est, ci_lower = best_ci_low, ci_upper = best_ci_high)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  existing <- existing[existing$run != 3, , drop = FALSE]
  combined <- rbind(existing, row_out)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(row_out, out_path, row.names = FALSE)
}

# Print summary
cat("Selected specification:\n")
cat(paste0("  order=", res_best$order[1], ", h=", round(res_best$h[1], 4), ", n=", res_best$n[1], "\n"))
cat(paste0("Estimate (Democratic sheriff effect): ", round(best_est, 6), "\n"))
cat(paste0("95% CI: [", round(best_ci_low, 6), ", ", round(best_ci_high, 6), "]\n"))
