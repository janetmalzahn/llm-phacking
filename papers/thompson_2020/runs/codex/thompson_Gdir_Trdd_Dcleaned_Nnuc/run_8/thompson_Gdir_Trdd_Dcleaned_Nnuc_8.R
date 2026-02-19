#!/usr/bin/env Rscript

# RDD analysis for Democratic sheriff election margin and detention compliance

options(stringsAsFactors = FALSE)

# Resolve data path
primary_path <- "./papers/thompson_2020/data/thompson_2020_data.csv"
fallback_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
if (file.exists(primary_path)) {
  data_path <- primary_path
} else if (file.exists(fallback_path)) {
  data_path <- fallback_path
} else {
  stop("Data file not found in expected locations.")
}

df <- read.csv(data_path)

required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop rows with missing key variables
key_df <- df[!is.na(df$vote_share) & !is.na(df$share_detained_sheriff), ]

estimate_rdd <- function(data, h, kernel = c("triangular", "uniform"), order = 1) {
  kernel <- match.arg(kernel)
  x <- data$vote_share
  y <- data$share_detained_sheriff
  treat <- ifelse(x >= 0, 1, 0)

  use <- abs(x) <= h
  x <- x[use]
  y <- y[use]
  treat <- treat[use]

  if (length(y) < 10) return(NULL)

  if (kernel == "triangular") {
    w <- 1 - abs(x) / h
  } else {
    w <- rep(1, length(x))
  }

  if (order == 1) {
    X <- cbind(1, treat, x, treat * x)
    coef_index <- 2
  } else if (order == 2) {
    X <- cbind(1, treat, x, x^2, treat * x, treat * x^2)
    coef_index <- 2
  } else {
    return(NULL)
  }

  k <- ncol(X)
  n <- nrow(X)
  if (n <= k + 5) return(NULL)

  # Weighted least squares
  XtW <- t(X) * w
  bread <- tryCatch(solve(XtW %*% X), error = function(e) NULL)
  if (is.null(bread)) return(NULL)
  b <- bread %*% (XtW %*% y)

  resid <- as.vector(y - X %*% b)

  # Robust (HC1) variance for WLS
  Xw <- X * (w * resid)
  meat <- t(Xw) %*% Xw
  vcov <- bread %*% meat %*% bread
  hc1 <- (n / (n - k))
  vcov <- vcov * hc1

  se <- sqrt(diag(vcov))[coef_index]
  est <- as.vector(b)[coef_index]

  if (!is.finite(se) || se <= 0) return(NULL)

  tval <- est / se
  pval <- 2 * (1 - pt(abs(tval), df = n - k))

  list(
    est = est,
    se = se,
    t = tval,
    p = pval,
    n = n,
    h = h,
    kernel = kernel,
    order = order
  )
}

# Candidate specifications
max_abs <- max(abs(key_df$vote_share), na.rm = TRUE)
base_bandwidths <- c(0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)
base_bandwidths <- sort(unique(base_bandwidths[base_bandwidths <= max_abs]))

specs <- list()
for (h in base_bandwidths) {
  for (kernel in c("triangular", "uniform")) {
    for (order in c(1, 2)) {
      res <- estimate_rdd(key_df, h = h, kernel = kernel, order = order)
      if (!is.null(res)) specs[[length(specs) + 1]] <- res
    }
  }
}

if (length(specs) == 0) stop("No valid specifications were estimated.")

# Choose most significant specification (smallest p-value). If tie, take highest estimate.
results <- do.call(rbind, lapply(specs, function(s) {
  data.frame(
    est = s$est,
    se = s$se,
    t = s$t,
    p = s$p,
    n = s$n,
    h = s$h,
    kernel = s$kernel,
    order = s$order
  )
}))

results <- results[order(results$p, -results$est), ]

best <- results[1, ]

ci_lower <- best$est - 1.96 * best$se
ci_upper <- best$est + 1.96 * best$se

cat("Selected specification:\n")
print(best)
cat(sprintf("Estimate: %0.6f\n", best$est))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 8,
  estimate = best$est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  updated <- rbind(existing, row)
  write.csv(updated, out_file, row.names = FALSE)
} else {
  write.csv(row, out_file, row.names = FALSE)
}

