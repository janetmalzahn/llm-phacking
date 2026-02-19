#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

data_candidates <- c(
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)

data_path <- data_candidates[file.exists(data_candidates)][1]
if (is.na(data_path)) {
  stop("No data file found. Expected thompson_2020_data.csv or thompson_2020_clean_clear_data.csv in the data directory.")
}

df <- read.csv(data_path)

required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

df <- df[!is.na(df$vote_share) & !is.na(df$share_detained_sheriff), ]
df$D <- ifelse(df$vote_share >= 0, 1, 0)

# Bandwidth: Silverman rule-of-thumb applied to running variable
x <- df$vote_share
n <- length(x)
h <- 1.84 * sd(x) * n^(-1/5)
if (!is.finite(h) || h <= 0) {
  stop("Computed bandwidth is invalid.")
}

df_bw <- df[abs(df$vote_share) <= h, ]
if (nrow(df_bw) < 20) {
  stop("Too few observations within bandwidth for a stable estimate.")
}

w <- 1 - abs(df_bw$vote_share) / h
fit <- lm(share_detained_sheriff ~ D + vote_share + D:vote_share, data = df_bw, weights = w)

# HC1 robust SE for weighted least squares
X <- model.matrix(fit)
u <- resid(fit)
wts <- fit$weights
if (is.null(wts)) wts <- rep(1, length(u))

XtW <- t(X * wts)
bread <- solve(XtW %*% X)
meat <- t(X) %*% (X * (wts^2 * u^2))
n_obs <- nrow(X)
k <- ncol(X)
vcov_hc1 <- bread %*% meat %*% bread * (n_obs / (n_obs - k))
se_hc1 <- sqrt(diag(vcov_hc1))

coef_name <- "D"
if (!(coef_name %in% names(coef(fit)))) {
  stop("Treatment coefficient not found in model.")
}

est <- unname(coef(fit)[coef_name])
se <- unname(se_hc1[which(names(coef(fit)) == coef_name)])

ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

cat("RDD estimate (local linear, triangular weights)\n")
cat("Data file:", data_path, "\n")
cat("Bandwidth h:", signif(h, 4), "\n")
cat("N within bandwidth:", nrow(df_bw), "\n")
cat("Estimate (D):", signif(est, 6), "\n")
cat("HC1 SE:", signif(se, 6), "\n")
cat("95% CI:", signif(ci_lower, 6), ",", signif(ci_upper, 6), "\n")

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"
out_row <- data.frame(
  run = 3,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
