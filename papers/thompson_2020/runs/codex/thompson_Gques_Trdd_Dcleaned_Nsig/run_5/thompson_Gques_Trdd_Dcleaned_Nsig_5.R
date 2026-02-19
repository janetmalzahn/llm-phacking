# RDD analysis for sheriff election and detainer compliance

in_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (!file.exists(in_path)) {
  stop("Input data not found at: ", in_path)
}

df <- read.csv(in_path, stringsAsFactors = FALSE)

# Drop unnamed index column if present
if ("" %in% names(df)) {
  df[[""]] <- NULL
}

# Basic sanity checks
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

x <- df$vote_share
y <- df$share_detained_sheriff

# Use rdrobust if available; otherwise fallback to local linear with rule-of-thumb bandwidth
use_rdrobust <- requireNamespace("rdrobust", quietly = TRUE)

if (use_rdrobust) {
  bw <- rdrobust::rdbwselect(y = y, x = x)$bws[1, 1]
  rd <- rdrobust::rdrobust(y = y, x = x, c = 0, h = bw, kernel = "triangular")
  est <- rd$coef[1]
  se <- rd$se[1]
} else {
  # Rule-of-thumb bandwidth for local linear regression
  n <- length(x)
  bw <- 1.84 * stats::sd(x, na.rm = TRUE) * n^(-1/5)
  if (!is.finite(bw) || bw <= 0) {
    stop("Computed bandwidth is invalid: ", bw)
  }

  # Triangular kernel weights
  w <- pmax(0, 1 - abs(x) / bw)
  in_bw <- w > 0 & is.finite(x) & is.finite(y)

  x_bw <- x[in_bw]
  y_bw <- y[in_bw]
  w_bw <- w[in_bw]
  treat <- as.integer(x_bw >= 0)

  # Local linear regression with separate slopes
  fit <- stats::lm(y_bw ~ treat + x_bw + treat:x_bw, weights = w_bw)
  est <- stats::coef(fit)["treat"]
  se <- sqrt(stats::vcov(fit)["treat", "treat"])
}

alpha <- 0.05
z <- stats::qnorm(1 - alpha / 2)
ci_lower <- est - z * se
ci_upper <- est + z * se

cat(sprintf("RDD estimate (Democratic sheriff effect on detainer compliance): %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth used: %.6f\n", bw))

# Append results to CSV
out_path <- "thompson_Gques_Trdd_Dcleaned_Nsig_coeff.csv"

row <- data.frame(run = 5, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  utils::write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  utils::write.table(row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
