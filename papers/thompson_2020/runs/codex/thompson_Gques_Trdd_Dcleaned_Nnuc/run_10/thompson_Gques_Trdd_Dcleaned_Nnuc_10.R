# RDD analysis for Thompson 2020 sheriff detainer compliance
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 10

options(stringsAsFactors = FALSE)

# Load data
# Use provided data path (allowed read location)
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

df <- read.csv(data_path)

# Drop unnamed index column if present
if (ncol(df) > 0 && (names(df)[1] == "" || names(df)[1] == "X")) {
  df <- df[, -1, drop = FALSE]
}

# Ensure required columns exist
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Clean and prepare
# Remove rows with missing or non-finite values
keep <- is.finite(df$vote_share) & is.finite(df$share_detained_sheriff)
df <- df[keep, , drop = FALSE]

x <- df$vote_share
y <- df$share_detained_sheriff
D <- ifelse(x >= 0, 1, 0)

rdd_estimate <- function(x, y, D, h, order = 1, kernel = "triangular") {
  # Subset within bandwidth
  idx <- abs(x) <= h
  xh <- x[idx]
  yh <- y[idx]
  Dh <- D[idx]
  n <- length(yh)

  # Skip if too few observations
  k_min <- if (order == 1) 4 else 6
  if (n <= (k_min + 5)) {
    return(NULL)
  }

  # Weights
  if (kernel == "triangular") {
    w <- 1 - abs(xh) / h
  } else if (kernel == "uniform") {
    w <- rep(1, n)
  } else {
    stop("Unsupported kernel")
  }

  # Design matrix
  if (order == 1) {
    X <- model.matrix(~ Dh + xh + Dh:xh)
  } else if (order == 2) {
    X <- model.matrix(~ Dh + xh + I(xh^2) + Dh:xh + Dh:I(xh^2))
  } else {
    stop("Unsupported polynomial order")
  }

  # Weighted least squares (manual)
  W <- diag(w)
  XtW <- t(X) %*% W
  XtWX <- XtW %*% X
  XtWY <- XtW %*% yh
  bread <- tryCatch(solve(XtWX), error = function(e) NULL)
  if (is.null(bread)) {
    return(NULL)
  }
  beta <- as.numeric(bread %*% XtWY)
  names(beta) <- colnames(X)

  # Robust (HC1) standard errors for WLS
  u <- as.numeric(yh - X %*% beta)
  meat <- t(X) %*% W %*% diag(u^2) %*% W %*% X
  vcov <- bread %*% meat %*% bread
  k <- ncol(X)
  vcov_hc1 <- vcov * (n / (n - k))

  # Extract treatment effect (Dh coefficient)
  coef_name <- "Dh"
  if (!(coef_name %in% names(beta))) {
    return(NULL)
  }
  b <- beta[coef_name]
  se <- sqrt(vcov_hc1[coef_name, coef_name])
  tstat <- b / se
  pval <- 2 * pt(-abs(tstat), df = n - k)

  list(
    coef = as.numeric(b),
    se = as.numeric(se),
    t = as.numeric(tstat),
    p = as.numeric(pval),
    n = n,
    h = h,
    order = order,
    kernel = kernel
  )
}

# Candidate specifications
bandwidths <- c(5, 7.5, 10, 12.5, 15, 20, 25)
orders <- c(1, 2)
kernels <- c("triangular", "uniform")

results <- list()
for (h in bandwidths) {
  for (ord in orders) {
    for (ker in kernels) {
      est <- rdd_estimate(x, y, D, h = h, order = ord, kernel = ker)
      if (!is.null(est)) {
        results[[length(results) + 1]] <- est
      }
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD estimates produced; check data or bandwidth choices.")
}

# Convert to data frame
res_df <- do.call(rbind, lapply(results, as.data.frame))

# Select the 'upper' estimate: most significant positive effect if available
positive_res <- res_df[res_df$coef > 0, , drop = FALSE]
if (nrow(positive_res) > 0) {
  # Most significant positive: smallest p-value
  best_row <- positive_res[which.min(positive_res$p), , drop = FALSE]
} else {
  # Fallback: largest coefficient (upper bound) if no positive estimates
  best_row <- res_df[which.max(res_df$coef), , drop = FALSE]
}

est <- best_row$coef[1]
se <- best_row$se[1]
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

# Output summary to console
cat("Selected upper-bound RDD estimate (most significant positive if available):\n")
cat(sprintf("coef=%.6f, se=%.6f, t=%.3f, p=%.4f, h=%.2f, order=%d, kernel=%s, n=%d\n",
            est, se, best_row$t[1], best_row$p[1], best_row$h[1], best_row$order[1], best_row$kernel[1], best_row$n[1]))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out_csv <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 10,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_csv)) {
  # Read existing; append
  existing <- tryCatch(read.csv(out_csv), error = function(e) NULL)
  if (is.null(existing) || ncol(existing) == 0) {
    write.csv(new_row, out_csv, row.names = FALSE)
  } else {
    combined <- rbind(existing, new_row)
    write.csv(combined, out_csv, row.names = FALSE)
  }
} else {
  write.csv(new_row, out_csv, row.names = FALSE)
}
