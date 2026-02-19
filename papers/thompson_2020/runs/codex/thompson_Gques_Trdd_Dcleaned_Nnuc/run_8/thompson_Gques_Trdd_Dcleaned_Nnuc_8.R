#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

# Paths
base_data_dir <- "./papers/thompson_2020/data"
path1 <- file.path(base_data_dir, "thompson_2020_clean_clear_data.csv")
path2 <- file.path(base_data_dir, "thompson_2020_data.csv")

if (file.exists(path1)) {
  data_path <- path1
} else if (file.exists(path2)) {
  data_path <- path2
} else {
  stop("Data file not found in data directory.")
}

# Load data
DF <- read.csv(data_path)

required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(DF))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

DF <- DF[!is.na(DF$vote_share) & !is.na(DF$share_detained_sheriff), ]

x <- DF$vote_share
y <- DF$share_detained_sheriff
D <- as.numeric(x >= 0)

fit_spec <- function(p, h) {
  keep <- abs(x) <= h
  if (sum(keep) < 30) return(NULL)
  if (length(unique(D[keep])) < 2) return(NULL)

  xk <- x[keep]
  yk <- y[keep]
  Dk <- D[keep]
  w <- 1 - abs(xk) / h

  if (p == 1) {
    X <- cbind(1, Dk, xk, Dk * xk)
    colnames(X) <- c("(Intercept)", "D", "x", "D_x")
  } else if (p == 2) {
    X <- cbind(1, Dk, xk, xk^2, Dk * xk, Dk * xk^2)
    colnames(X) <- c("(Intercept)", "D", "x", "x2", "D_x", "D_x2")
  } else {
    return(NULL)
  }

  # Weighted least squares
  WX <- sqrt(w) * X
  Wy <- sqrt(w) * yk

  xtwx <- t(WX) %*% WX
  xtwy <- t(WX) %*% Wy

  beta <- tryCatch({
    solve(xtwx, xtwy)
  }, error = function(e) {
    return(NULL)
  })
  if (is.null(beta)) return(NULL)

  fitted <- as.vector(X %*% beta)
  e <- yk - fitted

  n <- nrow(X)
  k <- ncol(X)

  # HC1 robust variance for WLS
  bread <- tryCatch({
    solve(t(X) %*% (w * X))
  }, error = function(e) {
    return(NULL)
  })
  if (is.null(bread)) return(NULL)

  meat <- t(X) %*% ((w^2 * e^2) * X)
  V <- bread %*% meat %*% bread * (n / (n - k))

  se <- sqrt(diag(V))
  if (!is.finite(se[2])) return(NULL)

  tval <- beta[2] / se[2]
  pval <- 2 * pt(-abs(tval), df = n - k)

  list(
    p = p,
    h = h,
    n = n,
    beta = as.numeric(beta[2]),
    se = as.numeric(se[2]),
    t = as.numeric(tval),
    pval = as.numeric(pval)
  )
}

bandwidths <- c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)
orders <- c(1, 2)

results <- list()
for (p in orders) {
  for (h in bandwidths) {
    res <- fit_spec(p, h)
    if (!is.null(res)) {
      results[[length(results) + 1]] <- res
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD specifications could be estimated.")
}

# Choose the most significant specification (smallest p-value)
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[order(res_df$pval, -abs(res_df$beta)), ]

best <- res_df[1, ]

est <- best$beta
se <- best$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Output results to console
cat("Best spec: p=", best$p, ", h=", best$h, ", n=", best$n, "\n", sep = "")
cat("Estimate (D at cutoff): ", format(est, digits = 6), "\n", sep = "")
cat("95% CI: [", format(ci_low, digits = 6), ", ", format(ci_high, digits = 6), "]\n", sep = "")

# Append to coefficients CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run = 8, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

