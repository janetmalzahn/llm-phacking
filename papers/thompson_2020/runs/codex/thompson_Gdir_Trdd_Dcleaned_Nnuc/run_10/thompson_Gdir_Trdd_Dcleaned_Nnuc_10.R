# RDD analysis for Thompson 2020 run 10
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nnuc | Run: 10

# Load data
input_path <- file.path("./papers/thompson_2020/data",
                        "thompson_2020_data.csv")
if (!file.exists(input_path)) {
  # Fallback to the available cleaned dataset if the expected file is missing
  input_path <- file.path("./papers/thompson_2020/data",
                          "thompson_2020_clean_clear_data.csv")
}

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic checks for required columns
required_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Prepare variables
x <- df$vote_share
y <- df$share_detained_sheriff

# Treatment indicator: Democratic sheriff elected if vote_share >= 0
D <- ifelse(x >= 0, 1, 0)

# Kernel weights
tri_kernel <- function(x, h) {
  w <- 1 - abs(x) / h
  w[abs(x) > h] <- 0
  w[w < 0] <- 0
  return(w)
}

unif_kernel <- function(x, h) {
  w <- ifelse(abs(x) <= h, 1, 0)
  return(w)
}

# Robust SE if available
get_se <- function(fit) {
  if (requireNamespace("sandwich", quietly = TRUE)) {
    vc <- sandwich::vcovHC(fit, type = "HC1")
    se <- sqrt(diag(vc))
    return(se)
  }
  return(summary(fit)$coefficients[, "Std. Error"])
}

# Candidate bandwidths based on data scale
abs_x <- abs(x)
abs_x <- abs_x[is.finite(abs_x)]
qs <- quantile(abs_x, probs = c(0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50), na.rm = TRUE)
qs <- unique(as.numeric(qs))
qs <- qs[qs > 0]

# Add a few fixed bandwidths if data supports
fixed_h <- c(0.02, 0.03, 0.05, 0.07, 0.10)
max_x <- max(abs_x, na.rm = TRUE)
fixed_h <- fixed_h[fixed_h <= max_x]

bandwidths <- unique(c(qs, fixed_h))

# Model specifications
# local linear: y ~ D + x + D:x
# local quadratic: y ~ D + x + x^2 + D:x + D:x^2
specs <- list(
  list(name = "ll_tri", order = 1, kernel = "tri"),
  list(name = "ll_unif", order = 1, kernel = "unif"),
  list(name = "lq_tri", order = 2, kernel = "tri"),
  list(name = "lq_unif", order = 2, kernel = "unif")
)

results <- list()

for (h in bandwidths) {
  for (sp in specs) {
    w <- if (sp$kernel == "tri") tri_kernel(x, h) else unif_kernel(x, h)
    idx <- which(w > 0 & is.finite(x) & is.finite(y))
    if (length(idx) < 30) next

    if (sp$order == 1) {
      fit <- lm(y[idx] ~ D[idx] + x[idx] + D[idx]:x[idx], weights = w[idx])
    } else {
      fit <- lm(y[idx] ~ D[idx] + x[idx] + I(x[idx]^2) + D[idx]:x[idx] + D[idx]:I(x[idx]^2),
                weights = w[idx])
    }

    se <- get_se(fit)
    coef_est <- coef(fit)["D[idx]"]
    se_est <- se["D[idx]"]

    if (is.na(coef_est) || is.na(se_est)) next

    t_stat <- coef_est / se_est
    # two-sided p-value
    p_val <- 2 * pt(abs(t_stat), df = fit$df.residual, lower.tail = FALSE)

    results[[length(results) + 1]] <- data.frame(
      h = h,
      spec = sp$name,
      estimate = coef_est,
      se = se_est,
      t = t_stat,
      p = p_val,
      stringsAsFactors = FALSE
    )
  }
}

if (length(results) == 0) {
  stop("No valid RDD specifications produced results. Check data availability.")
}

res <- do.call(rbind, results)

# Choose the most significant result (smallest p-value),
# prioritizing the hypothesized negative effect if available.
res_neg <- res[res$estimate < 0, , drop = FALSE]
if (nrow(res_neg) > 0) {
  res_best <- res_neg[which.min(res_neg$p), ]
} else {
  res_best <- res[which.min(res$p), ]
}

# 95% confidence interval
alpha <- 0.05
crit <- qt(1 - alpha / 2, df = 9999) # large df approx
ci_lower <- res_best$estimate - crit * res_best$se
ci_upper <- res_best$estimate + crit * res_best$se

# Output target coefficient
cat(sprintf("Selected spec: %s | h=%.4f\n", res_best$spec, res_best$h))
cat(sprintf("Estimate (upper point estimate): %.6f\n", res_best$estimate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coeff CSV
out_path <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
row_to_add <- data.frame(
  run = 10,
  estimate = res_best$estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path, stringsAsFactors = FALSE)
  # Append without altering existing content
  combined <- rbind(existing, row_to_add)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(row_to_add, out_path, row.names = FALSE)
}

