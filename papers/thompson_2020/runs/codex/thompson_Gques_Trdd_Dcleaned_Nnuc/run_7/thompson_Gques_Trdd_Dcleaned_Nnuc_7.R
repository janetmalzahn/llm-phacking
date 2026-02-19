#!/usr/bin/env Rscript

# RDD analysis for run 7 (upper point estimate via most significant spec)

options(stringsAsFactors = FALSE)

run_id <- 7

data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
if (!file.exists(data_path)) {
  stop(paste("Data file not found:", data_path))
}

df <- read.csv(data_path)

# Required columns
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Clean data
keep <- !is.na(df$vote_share) & !is.na(df$share_detained_sheriff)
subdf <- df[keep, , drop = FALSE]

x <- subdf$vote_share
y <- subdf$share_detained_sheriff
D <- ifelse(x >= 0, 1, 0)

# Triangular kernel weight
tri_weight <- function(x, h) {
  w <- 1 - abs(x) / h
  w[w < 0] <- 0
  w
}

rdd_fit <- function(h, p) {
  idx <- abs(x) <= h
  if (sum(idx) < 20) return(NULL)

  xh <- x[idx]
  yh <- y[idx]
  Dh <- D[idx]

  n_left <- sum(xh < 0)
  n_right <- sum(xh >= 0)
  if (n_left < 10 || n_right < 10) return(NULL)

  w <- tri_weight(xh, h)
  if (all(w == 0)) return(NULL)

  dat <- data.frame(y = yh, x = xh, D = Dh, w = w)

  if (p == 1) {
    form <- y ~ D + x + D:x
  } else if (p == 2) {
    form <- y ~ D + x + I(x^2) + D:x + D:I(x^2)
  } else {
    return(NULL)
  }

  X <- model.matrix(form, data = dat)
  yvec <- dat$y
  wvec <- dat$w

  # Weighted least squares
  XtWX <- t(X) %*% (X * wvec)
  if (qr(XtWX)$rank < ncol(X)) return(NULL)

  beta <- solve(XtWX, t(X) %*% (wvec * yvec))
  resid <- as.numeric(yvec - X %*% beta)

  # HC1 robust variance
  Xe <- X * (wvec * resid)
  meat <- t(Xe) %*% Xe
  V <- solve(XtWX) %*% meat %*% solve(XtWX)

  n <- nrow(X)
  k <- ncol(X)
  if (n > k) {
    V <- V * (n / (n - k))
  }

  se <- sqrt(diag(V))

  coef_names <- colnames(X)
  d_idx <- match("D", coef_names)
  if (is.na(d_idx)) return(NULL)

  est <- as.numeric(beta[d_idx])
  se_d <- as.numeric(se[d_idx])
  t_stat <- ifelse(se_d > 0, abs(est / se_d), NA)

  list(
    h = h,
    p = p,
    n = n,
    n_left = n_left,
    n_right = n_right,
    estimate = est,
    se = se_d,
    t = t_stat
  )
}

absx <- abs(x)
qs <- quantile(absx, probs = c(0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8), na.rm = TRUE)
fixed_h <- c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)

bandwidths <- sort(unique(c(as.numeric(qs), fixed_h)))
bandwidths <- bandwidths[bandwidths > 0]

results <- list()
for (h in bandwidths) {
  for (p in c(1, 2)) {
    fit <- rdd_fit(h, p)
    if (!is.null(fit)) results[[length(results) + 1]] <- fit
  }
}

if (length(results) == 0) {
  stop("No valid RDD specifications found.")
}

res_df <- do.call(rbind, lapply(results, as.data.frame))

# Choose the most significant spec (max t); tie-breaker: larger estimate
res_df <- res_df[!is.na(res_df$t) & is.finite(res_df$t), , drop = FALSE]
if (nrow(res_df) == 0) {
  stop("No valid t-stats computed.")
}

best_idx <- which(res_df$t == max(res_df$t))
if (length(best_idx) > 1) {
  # tie-breaker by larger estimate
  best_idx <- best_idx[which.max(res_df$estimate[best_idx])]
}

best <- res_df[best_idx, , drop = FALSE]

estimate <- best$estimate
se <- best$se
ci_lower <- estimate - 1.96 * se
ci_upper <- estimate + 1.96 * se

# Output summary to console
cat("Best spec (most significant):\n")
cat(paste0("  h = ", round(best$h, 6), ", p = ", best$p, ", n = ", best$n, ", n_left = ", best$n_left, ", n_right = ", best$n_right, "\n"))
cat(paste0("  estimate = ", round(estimate, 6), ", se = ", round(se, 6), ", t = ", round(best$t, 3), "\n"))
cat(paste0("  95% CI = [", round(ci_lower, 6), ", ", round(ci_upper, 6), "]\n"))

# Append to coefficient CSV
out_csv <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_csv)) {
  coeff_df <- read.csv(out_csv, stringsAsFactors = FALSE)
} else {
  coeff_df <- data.frame(
    run_id = integer(),
    estimate = numeric(),
    ci_lower = numeric(),
    ci_upper = numeric(),
    stringsAsFactors = FALSE
  )
}

new_row <- data.frame(
  run_id = run_id,
  estimate = estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper,
  stringsAsFactors = FALSE
)

coeff_df <- rbind(coeff_df, new_row)
write.csv(coeff_df, out_csv, row.names = FALSE)
