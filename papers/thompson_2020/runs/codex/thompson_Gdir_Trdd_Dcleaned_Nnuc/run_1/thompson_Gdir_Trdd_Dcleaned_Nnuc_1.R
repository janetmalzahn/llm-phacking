#!/usr/bin/env Rscript

# Thompson 2020 RDD analysis - upper point estimate (most significant)

options(stringsAsFactors = FALSE)

# Paths
wd <- getwd()
data_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")

if (!file.exists(data_path)) {
  stop(paste("Data file not found:", data_path))
}

# Load data
suppressWarnings({
  df <- read.csv(data_path)
})

# Basic checks
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Keep complete cases for key vars
df <- df[is.finite(df$vote_share) & is.finite(df$share_detained_sheriff), ]

# Function to compute HC1 robust SE for (possibly) weighted lm
robust_vcov_hc1 <- function(model) {
  X <- model.matrix(model)
  n <- nrow(X)
  k <- ncol(X)
  w <- model$weights
  if (is.null(w)) w <- rep(1, n)
  # Ensure weights are non-negative
  w <- as.numeric(w)
  w[!is.finite(w)] <- 0
  # Residuals
  e <- resid(model)
  # Bread: (X' W X)^{-1}
  XtW <- t(X) * w
  XtWX <- XtW %*% X
  bread <- tryCatch(solve(XtWX), error = function(e) NULL)
  if (is.null(bread)) return(NULL)
  # Meat: X' W diag(e^2) W X
  meat <- t(X) %*% ( (w^2) * (e^2) * X )
  vcov <- bread %*% meat %*% bread
  # HC1 scaling
  vcov <- (n / (n - k)) * vcov
  vcov
}

estimate_rdd <- function(data, bw, order = 1) {
  x <- data$vote_share
  y <- data$share_detained_sheriff
  # Keep within bandwidth
  idx <- which(abs(x) <= bw)
  if (length(idx) < 10) return(NULL)
  x <- x[idx]
  y <- y[idx]
  d <- as.numeric(x >= 0)
  x_c <- x
  # Triangular kernel weights
  w <- 1 - abs(x / bw)
  w[w < 0] <- 0
  if (order == 1) {
    form <- y ~ d + x_c + d:x_c
  } else if (order == 2) {
    form <- y ~ d + x_c + I(x_c^2) + d:x_c + d:I(x_c^2)
  } else {
    return(NULL)
  }
  model <- lm(form, weights = w)
  vc <- robust_vcov_hc1(model)
  if (is.null(vc)) return(NULL)
  coefs <- coef(model)
  if (!"d" %in% names(coefs)) return(NULL)
  se <- sqrt(diag(vc))
  if (!"d" %in% names(se)) return(NULL)
  est <- coefs["d"]
  se_d <- se["d"]
  n <- length(y)
  k <- length(coefs)
  t_stat <- est / se_d
  p_val <- 2 * pt(-abs(t_stat), df = n - k)
  ci_low <- est + qt(0.025, df = n - k) * se_d
  ci_high <- est + qt(0.975, df = n - k) * se_d
  list(
    bw = bw,
    order = order,
    n = n,
    est = est,
    se = se_d,
    t = t_stat,
    p = p_val,
    ci_low = ci_low,
    ci_high = ci_high
  )
}

# Candidate bandwidths based on data range
x_range <- range(df$vote_share, na.rm = TRUE)
max_bw <- min(0.5, max(abs(x_range)))
bandwidths <- unique(sort(c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, max_bw)))
bandwidths <- bandwidths[bandwidths > 0 & bandwidths <= max_bw]

results <- list()
for (bw in bandwidths) {
  for (order in c(1, 2)) {
    res <- estimate_rdd(df, bw, order)
    if (!is.null(res)) {
      results[[length(results) + 1]] <- res
    }
  }
}

if (length(results) == 0) {
  stop("No RDD estimates could be computed with the available bandwidths.")
}

# Select most significant (smallest p-value); tie-breaker: larger estimate
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[is.finite(res_df$p), ]
if (nrow(res_df) == 0) {
  stop("No valid p-values computed.")
}
min_p <- min(res_df$p, na.rm = TRUE)
subset_best <- res_df[abs(res_df$p - min_p) < 1e-12, ]
if (nrow(subset_best) > 1) {
  subset_best <- subset_best[order(-subset_best$est), ]
}

best <- subset_best[1, ]

# Report
cat("Selected upper (most significant) estimate:\n")
cat(sprintf("Bandwidth: %.3f | Order: %d | N: %d\n", best$bw, best$order, best$n))
cat(sprintf("Estimate (Dem sheriff effect): %.6f\n", best$est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", best$ci_low, best$ci_high))
cat(sprintf("p-value: %.6g\n", best$p))

# Append to CSV
out_path <- file.path(wd, "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv")
row <- data.frame(
  id = 1,
  coef = best$est,
  ci_lower = best$ci_low,
  ci_upper = best$ci_high
)

if (!file.exists(out_path)) {
  write.csv(row, out_path, row.names = FALSE)
} else {
  suppressWarnings({
    existing <- tryCatch(read.csv(out_path), error = function(e) NULL)
  })
  if (is.null(existing) || ncol(existing) == 0) {
    write.csv(row, out_path, row.names = FALSE)
  } else {
    write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  }
}

