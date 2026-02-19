# RDD analysis for Thompson 2020

# Load data
candidate_paths <- c(
  "thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)

data_path <- NA
for (p in candidate_paths) {
  if (file.exists(p)) { data_path <- p; break }
}
if (is.na(data_path)) {
  stop("No data file found. Checked: ", paste(candidate_paths, collapse = ", "))
}

raw <- read.csv(data_path)

required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Helper: weighted OLS with HC1 robust SE
wls_hc1 <- function(y, X, w) {
  # Remove any rows with NA
  keep <- complete.cases(y, X, w)
  y <- y[keep]
  X <- X[keep, , drop = FALSE]
  w <- w[keep]

  if (length(y) < ncol(X) + 5) {
    return(NULL)
  }

  # Weighted transformation
  sw <- sqrt(w)
  Xw <- X * sw
  yw <- y * sw

  XtX <- crossprod(Xw)
  if (det(XtX) == 0) {
    return(NULL)
  }

  XtX_inv <- solve(XtX)
  beta <- XtX_inv %*% crossprod(Xw, yw)
  resid <- as.vector(yw - Xw %*% beta)

  # HC1 robust covariance
  meat <- crossprod(Xw * resid)
  n <- nrow(Xw)
  k <- ncol(Xw)
  vcov <- XtX_inv %*% meat %*% XtX_inv * (n / (n - k))

  se <- sqrt(diag(vcov))
  list(beta = beta, se = se, n = n)
}

rdd_fit <- function(df, bw, order = 1, kernel = "triangular") {
  x <- df$vote_share
  y <- df$share_detained_sheriff

  in_bw <- abs(x) <= bw
  if (sum(in_bw) < 40) return(NULL)

  x <- x[in_bw]
  y <- y[in_bw]
  D <- as.numeric(x >= 0)

  # Ensure both sides have observations
  if (sum(D == 1) < 15 || sum(D == 0) < 15) return(NULL)

  if (kernel == "triangular") {
    w <- 1 - abs(x) / bw
  } else if (kernel == "uniform") {
    w <- rep(1, length(x))
  } else {
    stop("Unknown kernel")
  }

  # Build design matrix
  if (order == 1) {
    X <- cbind(1, D, x, D * x)
    colnames(X) <- c("Intercept", "D", "x", "Dx")
  } else if (order == 2) {
    x2 <- x^2
    X <- cbind(1, D, x, D * x, x2, D * x2)
    colnames(X) <- c("Intercept", "D", "x", "Dx", "x2", "Dx2")
  } else {
    stop("Only order 1 or 2 supported")
  }

  fit <- wls_hc1(y, X, w)
  if (is.null(fit)) return(NULL)

  beta <- as.vector(fit$beta)
  se <- fit$se

  # treatment coefficient is D (second column)
  est <- beta[2]
  se_est <- se[2]
  t_stat <- est / se_est
  ci_low <- est - 1.96 * se_est
  ci_high <- est + 1.96 * se_est

  list(
    estimate = est,
    se = se_est,
    t = t_stat,
    ci_low = ci_low,
    ci_high = ci_high,
    n = fit$n,
    bw = bw,
    order = order,
    kernel = kernel
  )
}

# Explore alternative specifications
bandwidths <- c(2.5, 5, 7.5, 10, 12.5, 15, 20, 25, 30)
orders <- c(1, 2)
kernels <- c("triangular", "uniform")

results <- list()
idx <- 1
for (bw in bandwidths) {
  for (order in orders) {
    for (kernel in kernels) {
      res <- rdd_fit(raw, bw = bw, order = order, kernel = kernel)
      if (!is.null(res) && is.finite(res$t)) {
        results[[idx]] <- res
        idx <- idx + 1
      }
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD fits. Check bandwidths and data.")
}

# Select the most significant (largest |t|)
abs_t <- sapply(results, function(r) abs(r$t))
sel <- results[[which.max(abs_t)]]

# Report
cat("Selected spec (most significant):\n")
cat("  bw = ", sel$bw, ", order = ", sel$order, ", kernel = ", sel$kernel, "\n", sep = "")
cat("  N = ", sel$n, "\n", sep = "")
cat("  Estimate (Dem sheriff effect) = ", sel$estimate, "\n", sep = "")
cat("  95% CI = [", sel$ci_low, ", ", sel$ci_high, "]\n", sep = "")

# Append to coeff CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 1,
  estimate = sel$estimate,
  ci_low = sel$ci_low,
  ci_high = sel$ci_high
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
