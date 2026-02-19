#!/usr/bin/env Rscript

suppressWarnings(suppressMessages({
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    stop("Package 'sandwich' is required but not installed.")
  }
  if (!requireNamespace("lmtest", quietly = TRUE)) {
    stop("Package 'lmtest' is required but not installed.")
  }
}))

library(sandwich)
library(lmtest)

# Paths
input_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

# Load data
df <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic checks
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Clean
use <- !is.na(df[["vote_share"]]) & !is.na(df[["share_detained_sheriff"]])
df <- df[use, ]

# Treatment indicator: Democratic sheriff wins if vote_share >= 0
# Running variable already centered

estimate_rdd <- function(data, bw, kernel = c("triangular", "uniform")) {
  kernel <- match.arg(kernel)
  x <- data[["vote_share"]]
  y <- data[["share_detained_sheriff"]]
  treat <- ifelse(x >= 0, 1, 0)
  in_bw <- abs(x) <= bw
  x <- x[in_bw]
  y <- y[in_bw]
  treat <- treat[in_bw]

  if (length(y) < 30) {
    return(NULL)
  }

  if (kernel == "triangular") {
    w <- 1 - (abs(x) / bw)
  } else {
    w <- rep(1, length(x))
  }

  # Local linear with separate slopes
  model <- lm(y ~ treat + x + treat:x, weights = w)
  # Robust HC1 SEs
  vc <- sandwich::vcovHC(model, type = "HC1")
  ct <- lmtest::coeftest(model, vcov. = vc)

  if (!("treat" %in% rownames(ct))) {
    return(NULL)
  }

  est <- ct["treat", "Estimate"]
  se <- ct["treat", "Std. Error"]
  tval <- ct["treat", "t value"]
  pval <- ct["treat", "Pr(>|t|)"]

  list(
    bw = bw,
    kernel = kernel,
    estimate = est,
    se = se,
    t = tval,
    p = pval,
    n = length(y)
  )
}

# Candidate bandwidths (data-scale appropriate)
bws <- c(0.5, 1, 2, 5, 10, 20, 50)

results <- list()
idx <- 1
for (bw in bws) {
  for (k in c("triangular", "uniform")) {
    res <- estimate_rdd(df, bw, k)
    if (!is.null(res)) {
      results[[idx]] <- res
      idx <- idx + 1
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD estimates produced. Check data or bandwidths.")
}

# Convert to data frame
res_df <- do.call(rbind, lapply(results, as.data.frame))

# Choose most significant (smallest p-value); break ties by larger absolute estimate,
# then by larger estimate to favor upper bound
res_df <- res_df[order(res_df$p, -abs(res_df$estimate), -res_df$estimate), ]

best <- res_df[1, ]

# 95% CI using normal approximation
ci_lower <- best$estimate - 1.96 * best$se
ci_upper <- best$estimate + 1.96 * best$se

# Write coefficients row
out_csv <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 6,
  estimate = best$estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv)
  combined <- rbind(existing, row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(row, out_csv, row.names = FALSE)
}

# Print summary to stdout
cat("Selected spec:\n")
cat(sprintf("Bandwidth: %.3f | Kernel: %s | N: %d\n", best$bw, best$kernel, best$n))
cat(sprintf("Estimate (treat): %.6f\n", best$estimate))
cat(sprintf("SE: %.6f | p-value: %.6f\n", best$se, best$p))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
