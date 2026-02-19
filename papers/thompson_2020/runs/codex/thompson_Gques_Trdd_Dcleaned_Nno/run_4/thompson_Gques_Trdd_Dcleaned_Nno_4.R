#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

# Paths
base_dir <- "./papers/thompson_2020/data"
preferred <- file.path(base_dir, "thompson_2020_data.csv")
fallback <- file.path(base_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(preferred)) {
  data_path <- preferred
} else if (file.exists(fallback)) {
  data_path <- fallback
} else {
  stop("No data file found in data directory.")
}

# Load data
D <- read.csv(data_path)

# Ensure required columns exist
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing <- setdiff(required_cols, names(D))
if (length(missing) > 0) {
  stop(paste("Missing required columns:", paste(missing, collapse = ", ")))
}

# Keep only complete cases for the key variables
D <- D[is.finite(D$vote_share) & is.finite(D$share_detained_sheriff), ]

x <- as.numeric(D$vote_share)
y <- as.numeric(D$share_detained_sheriff)

# RDD estimation
est <- NA_real_
se <- NA_real_
ci_low <- NA_real_
ci_high <- NA_real_

if (requireNamespace("rdrobust", quietly = TRUE)) {
  # Use rdrobust if available
  rd <- rdrobust::rdrobust(y, x, c = 0, p = 1, kernel = "triangular")
  # rdrobust returns: Estimate (tau), se, ci
  est <- as.numeric(rd$Estimate[1])
  se <- as.numeric(rd$se[1])
  ci_low <- as.numeric(rd$ci[1, 1])
  ci_high <- as.numeric(rd$ci[1, 2])
} else {
  # Manual local linear RDD with triangular kernel
  n <- length(x)
  # Simple bandwidth rule-of-thumb
  bw <- 1.84 * stats::sd(x) * n^(-1/5)
  if (!is.finite(bw) || bw <= 0) {
    bw <- stats::quantile(abs(x), 0.5, na.rm = TRUE)
  }

  w <- ifelse(abs(x) <= bw, 1 - abs(x) / bw, 0)
  treat <- ifelse(x >= 0, 1, 0)

  # Weighted local linear regression with interaction
  m <- stats::lm(y ~ treat + x + treat:x, weights = w)
  s <- summary(m)
  if (!"treat" %in% rownames(s$coefficients)) {
    stop("Failed to estimate treatment effect in manual RDD.")
  }
  est <- as.numeric(s$coefficients["treat", "Estimate"])
  se <- as.numeric(s$coefficients["treat", "Std. Error"])
  ci_low <- est - 1.96 * se
  ci_high <- est + 1.96 * se
}

# Report to console
cat("RDD estimate (Democratic sheriff effect):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_csv <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"
res <- data.frame(run_id = 4, estimate = est, ci_lower = ci_low, ci_upper = ci_high)
write.table(res, file = out_csv, sep = ",", row.names = FALSE,
            col.names = !file.exists(out_csv), append = file.exists(out_csv))
