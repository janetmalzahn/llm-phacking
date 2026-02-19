# RDD analysis for sheriff election partisanship and detainer compliance

# Paths
DATA_PATH <- "../../../../data/thompson_2020_clean_clear_data.csv"
OUT_COEFF <- "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv"
RUN_ID <- 8

# Load data
if (!file.exists(DATA_PATH)) {
  stop(paste("Data file not found:", DATA_PATH))
}

df <- read.csv(DATA_PATH)

# Required columns
req_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(req_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Running variable and outcome
x <- df$vote_share
y <- df$share_detained_sheriff

# Drop missing
keep <- is.finite(x) & is.finite(y)
if (!all(keep)) {
  x <- x[keep]
  y <- y[keep]
}

n <- length(x)

# Bandwidth selection (rule-of-thumb if rdrobust not available)
# Use rdrobust bandwidth if package is installed
bw <- NA_real_
if (requireNamespace("rdrobust", quietly = TRUE)) {
  bw_sel <- rdrobust::rdbwselect(y = y, x = x, c = 0)
  # Use MSE-optimal bandwidth for local linear (h)
  if (is.matrix(bw_sel$bws) && ("h" %in% colnames(bw_sel$bws))) {
    bw <- bw_sel$bws[1, "h"]
  }
} else {
  # Rule-of-thumb for local linear
  bw <- 1.5 * stats::sd(x) * n^(-1/5)
}
if (!is.finite(bw) || bw <= 0) {
  bw <- 1.5 * stats::sd(x) * n^(-1/5)
}

# Keep observations within bandwidth
in_bw <- abs(x) <= bw
x_bw <- x[in_bw]
y_bw <- y[in_bw]

# Treatment indicator
treat <- as.integer(x_bw >= 0)

# Triangular kernel weights
w <- (1 - abs(x_bw / bw))

# Local linear regression with interaction
model <- stats::lm(y_bw ~ treat + x_bw + treat:x_bw, weights = w)

# Coefficient and CI for treatment effect at cutoff
coef_est <- stats::coef(model)["treat"]
se_est <- summary(model)$coefficients["treat", "Std. Error"]

# 95% CI
alpha <- 0.05
df_resid <- stats::df.residual(model)
tcrit <- stats::qt(1 - alpha/2, df = df_resid)
ci_low <- coef_est - tcrit * se_est
ci_high <- coef_est + tcrit * se_est

# Print estimate
cat(sprintf("RDD estimate (local linear, bw=%.4f): %.6f\n", bw, coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to CSV
out_row <- data.frame(run = RUN_ID, coef = coef_est, ci_low = ci_low, ci_high = ci_high)
if (!file.exists(OUT_COEFF)) {
  write.table(out_row, OUT_COEFF, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(out_row, OUT_COEFF, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
