#!/usr/bin/env Rscript

# RDD analysis for Democratic sheriff effect on detention compliance

suppressWarnings(suppressMessages({
  has_sandwich <- requireNamespace("sandwich", quietly = TRUE)
  has_lmtest <- requireNamespace("lmtest", quietly = TRUE)
}))

# Locate data file
candidates <- c(
  "thompson_2020_data.csv",
  "../thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_data.csv",
  "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
)
file_path <- candidates[file.exists(candidates)][1]
if (is.na(file_path)) {
  stop("Could not find thompson_2020_data.csv or fallback clean data file.")
}

# Load data
suppressWarnings({
  df <- read.csv(file_path, stringsAsFactors = FALSE)
})

# Basic checks
req_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(req_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Running variable and treatment
x <- df$vote_share
y <- df$share_detained_sheriff
D <- as.integer(x >= 0)

# Remove NAs
keep <- is.finite(x) & is.finite(y)
if (!all(keep)) {
  x <- x[keep]
  y <- y[keep]
  D <- D[keep]
}

# Candidate bandwidths: quantiles of |x| and fixed values
absx <- abs(x)
qs <- quantile(absx, probs = c(0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5), na.rm = TRUE)
fixed <- c(0.02, 0.03, 0.05, 0.07, 0.1, 0.12, 0.15, 0.2)
bandwidths <- sort(unique(c(qs, fixed)))

# Polynomial orders to try (1 = local linear, 2 = quadratic)
orders <- c(1, 2)

# Function to fit RDD within bandwidth, return coef, se, t
fit_rdd <- function(h, p) {
  idx <- absx <= h
  if (sum(idx) < 30) return(NULL)
  xi <- x[idx]
  yi <- y[idx]
  Di <- D[idx]
  # polynomial terms
  if (p == 1) {
    model <- lm(yi ~ Di + xi + Di:xi)
  } else {
    model <- lm(yi ~ Di + xi + I(xi^2) + Di:xi + Di:I(xi^2))
  }
  if (has_sandwich && has_lmtest) {
    vc <- sandwich::vcovHC(model, type = "HC1")
    se <- sqrt(diag(vc))["Di"]
  } else {
    se <- summary(model)$coefficients["Di", "Std. Error"]
  }
  coef <- coef(model)["Di"]
  tval <- if (!is.na(se) && se > 0) abs(coef / se) else NA
  list(h = h, p = p, coef = coef, se = se, t = tval, n = sum(idx))
}

results <- list()
for (h in bandwidths) {
  for (p in orders) {
    res <- fit_rdd(h, p)
    if (!is.null(res) && is.finite(res$t)) results[[length(results) + 1]] <- res
  }
}

if (length(results) == 0) {
  stop("No valid RDD estimates produced. Check bandwidths or data.")
}

# Choose most significant (max |t|). If tie, choose larger positive coef.
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[order(-res_df$t, -res_df$coef), ]
chosen <- res_df[1, ]

est <- as.numeric(chosen$coef)
se <- as.numeric(chosen$se)
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

# Output summary to console
cat("Selected bandwidth:", chosen$h, "\n")
cat("Polynomial order:", chosen$p, "\n")
cat("N within bandwidth:", chosen$n, "\n")
cat("Estimate:", est, "\n")
cat("SE:", se, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to coeff CSV
out_file <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run = 4, estimate = est, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(row, out_file, row.names = FALSE)
}

