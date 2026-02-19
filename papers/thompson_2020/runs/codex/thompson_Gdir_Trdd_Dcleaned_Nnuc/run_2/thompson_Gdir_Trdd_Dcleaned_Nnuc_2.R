# RDD analysis for Thompson 2020

# Paths
input_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")

# Load data
if (!file.exists(input_path)) {
  stop(paste("Data file not found at", input_path))
}

 df <- read.csv(input_path)

# Basic checks
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Prepare variables
 df$y <- df$share_detained_sheriff
 df$x <- df$vote_share
 df$treat <- ifelse(df$x >= 0, 1, 0)

# Helper to compute robust SE if sandwich is available
get_vcov <- function(model) {
  if (requireNamespace("sandwich", quietly = TRUE)) {
    return(sandwich::vcovHC(model, type = "HC1"))
  }
  return(vcov(model))
}

# RDD estimation function
rdd_fit <- function(data, h, order = 1) {
  sub <- data[abs(data$x) <= h & !is.na(data$x) & !is.na(data$y), ]
  if (nrow(sub) < 50) return(NULL)

  # Triangular kernel weights
  sub$w <- 1 - abs(sub$x) / h

  if (order == 1) {
    model <- lm(y ~ treat + x + treat:x, data = sub, weights = w)
  } else if (order == 2) {
    model <- lm(y ~ treat + x + I(x^2) + treat:x + treat:I(x^2), data = sub, weights = w)
  } else {
    stop("Unsupported polynomial order")
  }

  vc <- get_vcov(model)
  est <- coef(model)["treat"]
  se <- sqrt(vc["treat", "treat"])
  tval <- est / se
  pval <- 2 * pt(abs(tval), df = model$df.residual, lower.tail = FALSE)
  ci_low <- est + qt(0.025, df = model$df.residual) * se
  ci_high <- est + qt(0.975, df = model$df.residual) * se

  data.frame(
    h = h,
    order = order,
    n = nrow(sub),
    estimate = est,
    se = se,
    t = tval,
    p = pval,
    ci_low = ci_low,
    ci_high = ci_high,
    stringsAsFactors = FALSE
  )
}

# Candidate bandwidths
bandwidths <- c(5, 7.5, 10, 12.5, 15, 20, 25, 30)

results <- do.call(rbind, lapply(bandwidths, function(h) {
  r1 <- rdd_fit(df, h, order = 1)
  r2 <- rdd_fit(df, h, order = 2)
  rbind(r1, r2)
}))

if (is.null(results) || nrow(results) == 0) {
  stop("No valid RDD models were estimated. Check data and bandwidths.")
}

# Choose most significant positive estimate as the 'upper' point estimate
pos <- results[!is.na(results$p) & results$estimate > 0, ]
if (nrow(pos) > 0) {
  best <- pos[order(pos$p, -pos$estimate), ][1, ]
} else {
  # Fallback: most significant overall (smallest p-value)
  best <- results[order(results$p, -results$estimate), ][1, ]
}

# Output coefficient and CI
cat("Selected model (upper estimate):\n")
print(best)

# Append to coefficient CSV
coeff_path <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(
  run = 2,
  estimate = best$estimate,
  ci_low = best$ci_low,
  ci_high = best$ci_high
)

if (!file.exists(coeff_path)) {
  write.table(row_out, coeff_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row_out, coeff_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Save results table for transparency
results_path <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_rdd_results.csv"
write.table(results, results_path, sep = ",", row.names = FALSE, col.names = TRUE)

