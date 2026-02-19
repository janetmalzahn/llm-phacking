#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)

# Data path resolution
base_data_dir <- "./papers/thompson_2020/data"
paths <- c(
  file.path(base_data_dir, "thompson_2020_data.csv"),
  file.path(base_data_dir, "thompson_2020_clean_clear_data.csv")
)
paths <- paths[file.exists(paths)]
if (length(paths) == 0) {
  stop("No data file found in data directory.")
}
data_path <- paths[1]

# Read data
df <- read.csv(data_path)

# Check required columns
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop missing values
df <- df[complete.cases(df[, required_cols]), ]

# Running variable and outcome
x <- df$vote_share
y <- df$share_detained_sheriff
D <- ifelse(x >= 0, 1, 0)

# Bandwidth selection (rule-of-thumb for local linear regression)
n <- length(x)
h <- 1.5 * stats::sd(x) * n^(-1/5)
if (!is.finite(h) || h <= 0) {
  stop("Invalid bandwidth computed.")
}

# Subset within bandwidth
in_bw <- abs(x) <= h
df_bw <- df[in_bw, ]
x_bw <- x[in_bw]
y_bw <- y[in_bw]
D_bw <- D[in_bw]

# Triangular kernel weights
w <- 1 - abs(x_bw) / h

# Design matrix for local linear RDD
X <- cbind(1, D_bw, x_bw, D_bw * x_bw)

# Weighted least squares via transformation
sw <- sqrt(w)
Xw <- X * sw
yw <- y_bw * sw

fit <- lm.fit(Xw, yw)
beta <- fit$coefficients
resid <- yw - Xw %*% beta

# Cluster-robust variance by election_id (CR1)
clusters <- df_bw$election_id
G <- length(unique(clusters))
N <- nrow(Xw)
K <- ncol(Xw)

bread <- solve(t(Xw) %*% Xw)
meat <- matrix(0, K, K)
for (g in unique(clusters)) {
  idx <- clusters == g
  Xg <- Xw[idx, , drop = FALSE]
  ug <- resid[idx]
  s <- t(Xg) %*% ug
  meat <- meat + s %*% t(s)
}

vcov <- bread %*% meat %*% bread
if (G > 1) {
  vcov <- vcov * (G / (G - 1)) * ((N - 1) / (N - K))
}
se <- sqrt(diag(vcov))

# Target coefficient (treatment effect at cutoff)
tau <- beta[2]
se_tau <- se[2]
ci_low <- tau - 1.96 * se_tau
ci_high <- tau + 1.96 * se_tau

# Report to console
cat("RDD estimate (tau):", tau, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("Bandwidth h:", h, "\n")
cat("N within bandwidth:", N, "\n")
cat("Clusters:", G, "\n")

# Append results to CSV in current working directory
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 2, coef = tau, ci_low = ci_low, ci_high = ci_high)
if (!file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
