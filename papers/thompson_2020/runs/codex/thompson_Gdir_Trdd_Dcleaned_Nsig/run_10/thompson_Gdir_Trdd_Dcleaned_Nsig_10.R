# RDD analysis for Democratic sheriff effect on detention compliance

# Paths
primary_path <- "./papers/thompson_2020/data/thompson_2020_data.csv"
fallback_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (file.exists(primary_path)) {
  data_path <- primary_path
} else if (file.exists(fallback_path)) {
  data_path <- fallback_path
} else {
  stop("No data file found at expected paths.")
}

# Load data
d <- read.csv(data_path, stringsAsFactors = FALSE)

required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required columns: ", paste(missing_cols, collapse = ", ")))
}

# Basic cleaning
# Keep complete cases for running variable and outcome
keep <- is.finite(d$vote_share) & is.finite(d$share_detained_sheriff)
d <- d[keep, ]

x <- d$vote_share
y <- d$share_detained_sheriff

# Try rdrobust if available for standard RDD
use_rdrobust <- requireNamespace("rdrobust", quietly = TRUE)

if (use_rdrobust) {
  r <- rdrobust::rdrobust(y = y, x = x, c = 0, kernel = "triangular")

  # Use conventional (tau.us) estimate and CI
  est <- as.numeric(r$Estimate[1, 1])

  # rdrobust ci matrix usually has lower/upper in first row
  ci_lower <- as.numeric(r$ci[1, 1])
  ci_upper <- as.numeric(r$ci[1, 2])

  method <- "rdrobust"
} else {
  # Fallback: local linear RDD with triangular kernel and rule-of-thumb bandwidth
  # Rule-of-thumb bandwidth
  bw <- 1.84 * stats::sd(x, na.rm = TRUE) * (length(x))^(-1/5)
  if (!is.finite(bw) || bw <= 0) {
    bw <- 0.5 * stats::sd(x, na.rm = TRUE)
  }

  dsub <- d[abs(d$vote_share) <= bw, ]
  dsub$treat <- as.integer(dsub$vote_share >= 0)
  dsub$x <- dsub$vote_share
  dsub$w <- pmax(0, 1 - abs(dsub$x) / bw)

  m <- lm(share_detained_sheriff ~ treat + x + treat:x, data = dsub, weights = w)

  est <- as.numeric(coef(m)["treat"])

  # Robust SE if available; otherwise conventional
  if (requireNamespace("sandwich", quietly = TRUE)) {
    vc <- sandwich::vcovHC(m, type = "HC1")
    se <- sqrt(vc["treat", "treat"])
  } else {
    se <- summary(m)$coefficients["treat", "Std. Error"]
  }

  df <- df.residual(m)
  tcrit <- stats::qt(0.975, df = df)
  ci_lower <- est - tcrit * se
  ci_upper <- est + tcrit * se

  method <- "local_linear"
}

# Report target coefficient
cat("RDD estimate (", method, "): ", est, "\n", sep = "")
cat("95% CI: [", ci_lower, ", ", ci_upper, "]\n", sep = "")

# Append results
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"

a <- data.frame(
  run = 10,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.table(
  a,
  file = out_path,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_path),
  append = file.exists(out_path)
)
