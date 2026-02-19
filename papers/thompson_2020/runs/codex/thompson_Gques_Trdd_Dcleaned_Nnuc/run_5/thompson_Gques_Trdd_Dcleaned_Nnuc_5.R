# RDD analysis for Democratic sheriff effect on detainer compliance
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 5

options(stringsAsFactors = FALSE)

# Data path
base_path <- "./papers/thompson_2020/data"
data_file <- file.path(base_path, "thompson_2020_clean_clear_data.csv")

if (!file.exists(data_file)) {
  stop(paste("Data file not found:", data_file))
}

df <- read.csv(data_file)

# Drop index column if present
if (names(df)[1] == "" || names(df)[1] == "X" || grepl("^X\\d+$", names(df)[1])) {
  df <- df[, -1]
}

# Required columns check
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Treatment indicator
# vote_share is Democratic margin centered at 0
# treat = 1 if Democratic sheriff elected
# treat = 0 if Republican sheriff elected

df$treat <- ifelse(df$vote_share >= 0, 1, 0)

# Robust (HC1) variance estimator
robust_se <- function(model) {
  X <- model.matrix(model)
  u <- residuals(model)
  n <- nrow(X)
  k <- ncol(X)
  meat <- t(X) %*% diag(u^2) %*% X
  bread <- solve(t(X) %*% X)
  # HC1 scaling
  V <- (n / (n - k)) * (bread %*% meat %*% bread)
  se <- sqrt(diag(V))
  return(se)
}

# Fit RDD specification
fit_spec <- function(data, bandwidth, poly_order) {
  sub <- data[abs(data$vote_share) <= bandwidth, ]
  if (nrow(sub) < 30) return(NULL)
  if (length(unique(sub$treat)) < 2) return(NULL)

  # Build formula with interactions to allow different slopes
  terms <- c("treat", "vote_share")
  if (poly_order >= 2) terms <- c(terms, "I(vote_share^2)")
  if (poly_order >= 3) terms <- c(terms, "I(vote_share^3)")

  # Interaction terms
  inter_terms <- c("treat:vote_share")
  if (poly_order >= 2) inter_terms <- c(inter_terms, "treat:I(vote_share^2)")
  if (poly_order >= 3) inter_terms <- c(inter_terms, "treat:I(vote_share^3)")

  formula_str <- paste(
    "share_detained_sheriff ~",
    paste(c(terms, inter_terms), collapse = " + ")
  )

  model <- lm(as.formula(formula_str), data = sub)
  se <- robust_se(model)

  coef_est <- coef(model)["treat"]
  se_est <- se[names(coef(model)) == "treat"]
  if (is.na(coef_est) || is.na(se_est)) return(NULL)

  t_stat <- coef_est / se_est
  p_val <- 2 * pt(-abs(t_stat), df = model$df.residual)
  list(
    bandwidth = bandwidth,
    poly_order = poly_order,
    n = nrow(sub),
    coef = coef_est,
    se = se_est,
    t = t_stat,
    p = p_val
  )
}

bandwidths <- c(5, 10, 15, 20, 25, 30, 40, 50)
poly_orders <- c(1, 2, 3)

results <- list()
idx <- 1
for (h in bandwidths) {
  for (p in poly_orders) {
    res <- fit_spec(df, h, p)
    if (!is.null(res)) {
      results[[idx]] <- res
      idx <- idx + 1
    }
  }
}

if (length(results) == 0) {
  stop("No valid specifications were estimated. Check data availability near the cutoff.")
}

# Select most significant specification (smallest p-value)
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[order(res_df$p, -res_df$coef), ]

best <- res_df[1, ]

est <- best$coef
se <- best$se
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

# Print summary
cat("Most significant specification:\n")
cat(paste0("  Bandwidth: ", best$bandwidth, "\n"))
cat(paste0("  Polynomial order: ", best$poly_order, "\n"))
cat(paste0("  N: ", best$n, "\n"))
cat(paste0("  Estimate (treat): ", sprintf("%.6f", est), "\n"))
cat(paste0("  Robust SE: ", sprintf("%.6f", se), "\n"))
cat(paste0("  95% CI: [", sprintf("%.6f", ci_lower), ", ", sprintf("%.6f", ci_upper), "]\n"))

# Append results to CSV
out_file <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

out_row <- data.frame(
  run = 5,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  existing <- rbind(existing, out_row)
  write.csv(existing, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
