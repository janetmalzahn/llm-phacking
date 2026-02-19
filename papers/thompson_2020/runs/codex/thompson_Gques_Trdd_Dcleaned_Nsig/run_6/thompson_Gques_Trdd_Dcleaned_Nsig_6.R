# RDD analysis for Democratic sheriff effect on detainer compliance

# Paths
wd <- getwd()
data_dir <- "./papers/thompson_2020/data"
file_primary <- file.path(data_dir, "thompson_2020_data.csv")
file_fallback <- file.path(data_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(file_primary)) {
  data_file <- file_primary
} else if (file.exists(file_fallback)) {
  data_file <- file_fallback
} else {
  stop("No data file found in data directory.")
}

df <- read.csv(data_file, stringsAsFactors = FALSE)

# Required columns
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Running variable and outcome
x <- df$vote_share
y <- df$share_detained_sheriff

# Drop missing
ok <- is.finite(x) & is.finite(y)
x <- x[ok]
y <- y[ok]

# Treatment indicator
D <- ifelse(x >= 0, 1, 0)

# Bandwidth selection
n <- length(x)
# Rule-of-thumb bandwidth for local linear
h_rot <- 1.84 * stats::sd(x) * n^(-1/5)
if (!is.finite(h_rot) || h_rot <= 0) {
  h_rot <- stats::sd(x)
}

# Use rdrobust if available
use_rdrobust <- requireNamespace("rdrobust", quietly = TRUE)
if (use_rdrobust) {
  rd <- rdrobust::rdrobust(y = y, x = x, c = 0, kernel = "triangular", p = 1)
  est <- as.numeric(rd$coef[1])
  se <- as.numeric(rd$se[1])
  ci <- c(est - 1.96 * se, est + 1.96 * se)
} else {
  # Local linear with triangular kernel within bandwidth
  h <- h_rot
  w <- (1 - abs(x) / h)
  w[abs(x) > h] <- 0
  # Keep only positive weights
  keep <- w > 0
  xk <- x[keep]
  yk <- y[keep]
  Dk <- ifelse(xk >= 0, 1, 0)
  wk <- w[keep]
  # Fit weighted local linear with interaction
  fit <- stats::lm(yk ~ Dk + xk + Dk:xk, weights = wk)
  est <- as.numeric(coef(fit)["Dk"])

  # Robust SE if sandwich available, else conventional
  if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
    vc <- sandwich::vcovHC(fit, type = "HC1")
    se <- sqrt(diag(vc))["Dk"]
  } else {
    se <- summary(fit)$coefficients["Dk", "Std. Error"]
  }
  ci <- c(est - 1.96 * se, est + 1.96 * se)
}

# Output coefficient CSV
out_csv <- file.path(wd, "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv")
row <- data.frame(run = 6, coef = est, ci_lower = ci[1], ci_upper = ci[2])

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  updated <- rbind(existing, row)
  write.csv(updated, out_csv, row.names = FALSE)
} else {
  write.csv(row, out_csv, row.names = FALSE)
}

# Print results
cat("RDD estimate (Democratic sheriff effect):\n")
cat(sprintf("coef = %.6f\n", est))
cat(sprintf("95%% CI = [%.6f, %.6f]\n", ci[1], ci[2]))
