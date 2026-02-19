# RDD analysis for Democratic sheriff effect on detainer compliance

# Data path resolution
primary_path <- "thompson_2020_data.csv"
alt_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
if (file.exists(primary_path)) {
  data_path <- primary_path
} else if (file.exists(alt_path)) {
  data_path <- alt_path
} else {
  stop("Data file not found. Expected thompson_2020_data.csv in cwd or thompson_2020_clean_clear_data.csv in data dir.")
}

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Required columns
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Prepare variables
x <- df$vote_share
y <- df$share_detained_sheriff
keep <- is.finite(x) & is.finite(y)
x <- x[keep]
y <- y[keep]

if (length(x) < 20) {
  stop("Not enough observations after filtering NAs.")
}

# Bandwidth selection (rule-of-thumb for local linear regression)
# h = 1.84 * sd(x) * n^(-1/5)
# Cap to range to avoid empty windows in small samples.
n <- length(x)
rx <- range(x)
h <- 1.84 * sd(x) * n^(-1/5)
max_h <- max(abs(rx))
if (!is.finite(h) || h <= 0) {
  stop("Invalid bandwidth computed.")
}
if (h > max_h) {
  h <- max_h
}

# Subset within bandwidth and compute triangular weights
in_bw <- abs(x) <= h
xw <- x[in_bw]
yw <- y[in_bw]

if (length(xw) < 20 || sum(xw >= 0) < 5 || sum(xw < 0) < 5) {
  stop("Insufficient observations within bandwidth on both sides of cutoff.")
}

w <- 1 - abs(xw / h)

# RDD local linear model: y = a + tau * D + b * x + c * D*x + e
D <- as.numeric(xw >= 0)
X <- cbind(1, D, xw, D * xw)

# Weighted least squares
W <- diag(w)
XtW <- t(X) %*% W
beta <- solve(XtW %*% X, XtW %*% yw)

# Residuals
resid <- yw - X %*% beta
k <- ncol(X)

# HC1 robust variance for WLS
# V = (X'WX)^{-1} (X' W diag(resid^2) W X) (X'WX)^{-1} * n/(n-k)
meat <- t(X) %*% (W %*% diag(as.numeric(resid^2)) %*% W) %*% X
bread <- solve(XtW %*% X)
V <- bread %*% meat %*% bread * (length(yw) / (length(yw) - k))
se <- sqrt(diag(V))

# Target coefficient is tau on D (second element)
coef_tau <- as.numeric(beta[2])
se_tau <- as.numeric(se[2])

# 95% CI
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
ci_low <- coef_tau - z * se_tau
ci_high <- coef_tau + z * se_tau

# Print results
cat("RDD estimate (tau):", coef_tau, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("Bandwidth used:", h, "\n")
cat("N within bandwidth:", length(yw), "\n")

# Append to results CSV
out_file <- "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 4, coef = coef_tau, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", col.names = TRUE, row.names = FALSE, append = FALSE)
}
