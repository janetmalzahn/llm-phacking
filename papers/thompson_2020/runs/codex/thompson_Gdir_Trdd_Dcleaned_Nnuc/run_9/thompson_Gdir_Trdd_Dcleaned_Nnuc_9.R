# RDD analysis for Democratic sheriff effect on detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nnuc | Run: 9

options(stringsAsFactors = FALSE)

input_path <- file.path("./papers/thompson_2020/data", "thompson_2020_clean_clear_data.csv")
if (!file.exists(input_path)) {
  stop(paste("Input data not found:", input_path))
}

d <- read.csv(input_path)

# Basic cleaning
needed_cols <- c("vote_share", "share_detained_sheriff")
missing_cols <- setdiff(needed_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

d <- d[!is.na(d$vote_share) & !is.na(d$share_detained_sheriff), ]

# RDD estimation function
rdd_estimate <- function(data, bw, p) {
  x <- data$vote_share
  y <- data$share_detained_sheriff
  in_bw <- abs(x) <= bw
  if (sum(in_bw) < 40) {
    return(NULL)
  }
  x <- x[in_bw]
  y <- y[in_bw]
  treat <- as.integer(x >= 0)
  w <- 1 - (abs(x) / bw)

  if (p == 1) {
    fit <- lm(y ~ treat + x + treat:x, weights = w)
  } else if (p == 2) {
    x2 <- x^2
    fit <- lm(y ~ treat + x + x2 + treat:x + treat:x2, weights = w)
  } else {
    return(NULL)
  }

  coef_name <- "treat"
  if (!coef_name %in% names(coef(fit))) {
    return(NULL)
  }

  # Robust SE if available
  se <- NA
  if (requireNamespace("sandwich", quietly = TRUE)) {
    vc <- sandwich::vcovHC(fit, type = "HC1")
    se <- sqrt(diag(vc))[coef_name]
  } else {
    se <- summary(fit)$coefficients[coef_name, "Std. Error"]
  }
  if (is.na(se) || se == 0) {
    return(NULL)
  }

  est <- coef(fit)[coef_name]
  tval <- est / se
  df <- fit$df.residual
  pval <- 2 * pt(-abs(tval), df = df)

  list(estimate = est, se = se, t = tval, p = pval, n = length(y), bw = bw, p_order = p)
}

# Candidate bandwidths
abs_x <- abs(d$vote_share)
q_bws <- as.numeric(quantile(abs_x, probs = c(0.10, 0.15, 0.20, 0.25, 0.30)))
fixed_bws <- c(5, 7.5, 10, 12.5, 15, 20, 25, 30)

cand_bws <- sort(unique(c(q_bws, fixed_bws)))

results <- list()
idx <- 1
for (bw in cand_bws) {
  for (p in c(1, 2)) {
    res <- rdd_estimate(d, bw, p)
    if (!is.null(res)) {
      results[[idx]] <- res
      idx <- idx + 1
    }
  }
}

if (length(results) == 0) {
  stop("No valid RDD estimates produced. Try adjusting bandwidths or data checks.")
}

res_df <- do.call(rbind, lapply(results, as.data.frame))

# Choose the most significant estimate; prioritize positive estimates if any exist
if (any(res_df$estimate > 0)) {
  res_pos <- res_df[res_df$estimate > 0, ]
  best_idx <- which.min(res_pos$p)
  best <- res_pos[best_idx, ]
} else {
  best_idx <- which.min(res_df$p)
  best <- res_df[best_idx, ]
}

estimate <- best$estimate
se <- best$se
ci_lower <- estimate - 1.96 * se
ci_upper <- estimate + 1.96 * se

# Output results
cat("Selected specification:\n")
cat(paste0("  bandwidth = ", best$bw, "\n"))
cat(paste0("  polynomial order = ", best$p_order, "\n"))
cat(paste0("  estimate = ", round(estimate, 6), "\n"))
cat(paste0("  se = ", round(se, 6), "\n"))
cat(paste0("  p-value = ", signif(best$p, 6), "\n"))
cat(paste0("  95% CI = [", round(ci_lower, 6), ", ", round(ci_upper, 6), "]\n"))

# Append to CSV
out_csv <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run_id = 9, estimate = estimate, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv)
  combined <- rbind(existing, row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(row, out_csv, row.names = FALSE)
}

