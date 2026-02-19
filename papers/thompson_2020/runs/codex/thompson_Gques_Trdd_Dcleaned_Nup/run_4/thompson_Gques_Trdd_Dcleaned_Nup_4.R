# RDD analysis for Thompson 2020
options(stringsAsFactors = FALSE)

# Paths
base_dir <- "./papers/thompson_2020/data"
path1 <- file.path(base_dir, "thompson_2020_data.csv")
path2 <- file.path(base_dir, "thompson_2020_clean_clear_data.csv")

if (file.exists(path1)) {
  data_path <- path1
} else if (file.exists(path2)) {
  data_path <- path2
} else {
  stop("No data file found in data directory.")
}

d <- read.csv(data_path)

# Basic checks
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Drop missing outcome or running variable
analysis_data <- d[!is.na(d$vote_share) & !is.na(d$share_detained_sheriff), ]

# RDD using rdrobust if available; fallback to local linear with bandwidth via lm for transparency
use_rdrobust <- requireNamespace("rdrobust", quietly = TRUE)

if (use_rdrobust) {
  # Local linear RD with MSE-optimal bandwidth, triangular kernel
  rd_out <- rdrobust::rdrobust(
    y = analysis_data$share_detained_sheriff,
    x = analysis_data$vote_share,
    c = 0,
    p = 1,
    kernel = "triangular",
    bwselect = "mserd"
  )
  coef_est <- rd_out$Estimate[1]
  ci_low <- rd_out$ci[1, 1]
  ci_high <- rd_out$ci[1, 2]
} else {
  # Fallback: manual local linear using a symmetric bandwidth from Imbens-Kalyanaraman
  # Use a simple rule-of-thumb bandwidth if needed
  x <- analysis_data$vote_share
  y <- analysis_data$share_detained_sheriff
  # Rule-of-thumb bandwidth: 0.5 * sd(x) (pragmatic fallback)
  h <- 0.5 * stats::sd(x, na.rm = TRUE)
  in_band <- abs(x) <= h
  # Local linear with interaction
  fit <- lm(y[in_band] ~ x[in_band] + I(x[in_band] >= 0) + x[in_band]:I(x[in_band] >= 0))
  coef_est <- coef(fit)["I(x[in_band] >= 0)TRUE"]
  # Robust-ish CI using conventional SE
  se <- summary(fit)$coefficients["I(x[in_band] >= 0)TRUE", "Std. Error"]
  ci_low <- coef_est - 1.96 * se
  ci_high <- coef_est + 1.96 * se
}

# Write/append coefficient row
out_path <- "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv"

if (!file.exists(out_path)) {
  out_df <- data.frame(run = 4, coef = coef_est, ci_low = ci_low, ci_high = ci_high)
  write.table(out_df, file = out_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  out_df <- data.frame(run = 4, coef = coef_est, ci_low = ci_low, ci_high = ci_high)
  write.table(out_df, file = out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print result
cat("RDD estimate (Dem sheriff effect):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
