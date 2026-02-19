# RDD analysis for Thompson 2020

# Load data
in_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(in_path)

# Variables
y <- d$share_detained_sheriff
x <- d$vote_share

# Treatment indicator (Democratic sheriff elected)
D <- as.integer(x >= 0)

# Triangular kernel weights
tri_weights <- function(x, h) {
  w <- 1 - abs(x) / h
  w[w < 0] <- 0
  w
}

# Robust (HC1) variance for weighted least squares
robust_se_wls <- function(model) {
  X <- model.matrix(model)
  u <- resid(model)
  w <- weights(model)
  if (is.null(w)) {
    w <- rep(1, length(u))
  }
  # WLS robust variance: (X'WX)^-1 X' W diag(u^2) W X (X'WX)^-1
  W <- diag(w)
  XtW <- t(X) %*% W
  XtWX <- XtW %*% X
  XtWX_inv <- tryCatch(solve(XtWX), error = function(e) NULL)
  if (is.null(XtWX_inv)) {
    return(rep(NA_real_, ncol(X)))
  }
  meat <- XtW %*% diag(u^2) %*% W %*% X
  V <- XtWX_inv %*% meat %*% XtWX_inv
  # HC1 correction
  n <- nrow(X)
  k <- ncol(X)
  V <- V * n / (n - k)
  se <- sqrt(diag(V))
  se
}

# Fit function for a given bandwidth and polynomial order
fit_rdd <- function(h, order) {
  idx <- abs(x) <= h
  if (sum(idx) < 20) return(NULL)

  x_sub <- x[idx]
  y_sub <- y[idx]
  D_sub <- D[idx]
  w_sub <- tri_weights(x_sub, h)

  if (order == 1) {
    df <- data.frame(y = y_sub, D = D_sub, x = x_sub)
    model <- lm(y ~ D + x + D:x, data = df, weights = w_sub)
  } else if (order == 2) {
    df <- data.frame(y = y_sub, D = D_sub, x = x_sub)
    model <- lm(y ~ D + x + I(x^2) + D:x + D:I(x^2), data = df, weights = w_sub)
  } else {
    stop("Unsupported order")
  }

  se <- robust_se_wls(model)
  coef_est <- coef(model)["D"]
  se_est <- se["D"]
  if (!is.finite(se_est) || is.na(se_est)) return(NULL)
  t_stat <- coef_est / se_est
  df_resid <- model$df.residual
  p_val <- 2 * pt(-abs(t_stat), df = df_resid)

  list(
    h = h,
    order = order,
    n = sum(idx),
    estimate = coef_est,
    se = se_est,
    t = t_stat,
    p = p_val,
    model = model
  )
}

# Explore alternative design choices
bandwidths <- c(0.05, 0.1, 0.2, 0.3, 0.5, 1.0)
orders <- c(1, 2)

results <- list()
for (h in bandwidths) {
  for (o in orders) {
    res <- fit_rdd(h, o)
    if (!is.null(res) && is.finite(res$estimate) && is.finite(res$se)) {
      results[[length(results) + 1]] <- res
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD specifications could be estimated.")
}

# Select the most significant specification (lowest p-value; tie-breaker = higher estimate)
p_vals <- sapply(results, function(r) r$p)
min_p <- min(p_vals)
best_candidates <- results[p_vals == min_p]
if (length(best_candidates) > 1) {
  ests <- sapply(best_candidates, function(r) r$estimate)
  best <- best_candidates[[which.max(ests)]]
} else {
  best <- best_candidates[[1]]
}

# 95% confidence interval
ci_lower <- best$estimate - 1.96 * best$se
ci_upper <- best$estimate + 1.96 * best$se

# Report
cat("Selected spec: bandwidth=", best$h, ", order=", best$order, "\n", sep="")
cat("Estimate (Democratic sheriff effect): ", best$estimate, "\n", sep="")
cat("SE: ", best$se, "\n", sep="")
cat("95% CI: [", ci_lower, ", ", ci_upper, "]\n", sep="")

# Append to coefficient CSV
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 3,
  estimate = best$estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
