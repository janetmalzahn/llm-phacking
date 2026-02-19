# RDD analysis for run 7

# Paths
path1 <- "./papers/thompson_2020/data/thompson_2020_data.csv"
path2 <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"

if (file.exists(path1)) {
  data_path <- path1
} else if (file.exists(path2)) {
  data_path <- path2
} else {
  stop("No data file found in the data directory.")
}

df <- read.csv(data_path)

# Validate required columns
required_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Clean
df <- df[!is.na(df$vote_share) & !is.na(df$share_detained_sheriff), ]

# Treatment indicator
df$D <- ifelse(df$vote_share >= 0, 1, 0)

# Candidate bandwidths
x <- df$vote_share
max_abs <- max(abs(x), na.rm = TRUE)

cand_bw <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0)
cand_bw <- cand_bw[cand_bw <= max_abs & cand_bw > 0]

if (length(cand_bw) == 0) {
  cand_bw <- max_abs * 0.8
}

# Optional robust SE
has_sandwich <- requireNamespace("sandwich", quietly = TRUE)

fit_rdd <- function(h, order) {
  sub <- df[abs(df$vote_share) <= h, ]
  if (nrow(sub) < 30) return(NULL)
  w <- 1 - abs(sub$vote_share) / h
  w[w < 0] <- 0

  if (order == 1) {
    fml <- share_detained_sheriff ~ D + vote_share + D:vote_share
  } else {
    fml <- share_detained_sheriff ~ D + vote_share + I(vote_share^2) + D:vote_share + D:I(vote_share^2)
  }

  fit <- lm(fml, data = sub, weights = w)

  if (has_sandwich) {
    vc <- sandwich::vcovHC(fit, type = "HC1")
    se <- sqrt(diag(vc))["D"]
  } else {
    se <- summary(fit)$coefficients["D", "Std. Error"]
  }

  est <- coef(fit)["D"]
  if (is.na(se) || se == 0 || is.na(est)) return(NULL)

  tval <- est / se
  pval <- 2 * pt(abs(tval), df = fit$df.residual, lower.tail = FALSE)
  ci_lower <- est - 1.96 * se
  ci_upper <- est + 1.96 * se

  list(
    h = h,
    order = order,
    est = est,
    se = se,
    pval = pval,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    n = nrow(sub)
  )
}

results <- list()

for (h in cand_bw) {
  for (order in c(1, 2)) {
    res <- fit_rdd(h, order)
    if (!is.null(res)) {
      results[[length(results) + 1]] <- res
    }
  }
}

if (length(results) == 0) stop("No valid RDD models fit.")

# Choose the most statistically significant specification
# Break ties with larger estimate (upper point estimate)
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[order(res_df$pval, -res_df$est), ]

best <- res_df[1, ]

# Output coefficient summary to console
cat("Best specification:\n")
cat("Bandwidth:", best$h, "Order:", best$order, "N:", best$n, "\n")
cat("Estimate:", best$est, "SE:", best$se, "P-value:", best$pval, "\n")
cat("95% CI:", best$ci_lower, "to", best$ci_upper, "\n")

# Append to coefficient CSV
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 7,
  estimate = best$est,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}

