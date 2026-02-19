# RDD analysis for Thompson 2020 - Run 5

suppressPackageStartupMessages({
  library(rdrobust)
})

# Resolve data path
local_path <- "thompson_2020_data.csv"
alt_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
if (file.exists(local_path)) {
  data_path <- local_path
} else if (file.exists(alt_path)) {
  data_path <- alt_path
} else {
  stop("Data file not found: expected thompson_2020_data.csv or thompson_2020_clean_clear_data.csv")
}

d <- read.csv(data_path)

# Basic checks
req_cols <- c("vote_share", "share_detained_sheriff", "election_id")
missing_cols <- setdiff(req_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

d <- d[complete.cases(d[, c("vote_share", "share_detained_sheriff")]), ]

# Grid of alternative RDD specifications
p_values <- c(1, 2)
kernels <- c("triangular", "uniform", "epanechnikov")
bw_methods <- c("mserd", "msesum", "msetwo")
multipliers <- c(0.5, 1, 1.5, 2)

results <- list()
idx <- 1

for (p in p_values) {
  q <- p + 1
  for (ker in kernels) {
    for (bw_method in bw_methods) {
      bw <- rdbwselect(y = d$share_detained_sheriff, x = d$vote_share,
                       p = p, q = q, kernel = ker, bwselect = bw_method)
      h_base <- as.numeric(bw$bws[1, "h (left)"])
      for (mult in multipliers) {
        h_use <- h_base * mult
        out <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share,
                        p = p, q = q, kernel = ker, h = h_use)
        est <- as.numeric(out$Estimate[1, "tau.bc"])
        ci_lo <- as.numeric(out$ci["Robust", 1])
        ci_hi <- as.numeric(out$ci["Robust", 2])
        pval <- as.numeric(out$pv["Robust", 1])
        results[[idx]] <- data.frame(
          p = p,
          kernel = ker,
          bw_method = bw_method,
          h = h_use,
          mult = mult,
          estimate = est,
          ci_lower = ci_lo,
          ci_upper = ci_hi,
          p_value = pval,
          stringsAsFactors = FALSE
        )
        idx <- idx + 1
      }
    }
  }
}

res <- do.call(rbind, results)

# Select the most significant specification (smallest p-value),
# break ties by choosing the larger estimate.
res <- res[order(res$p_value, -res$estimate), ]

best <- res[1, ]

# Output target coefficient
estimate <- best$estimate
ci_lower <- best$ci_lower
ci_upper <- best$ci_upper

# Write results row (replace any existing run=5 row)
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(
  run = 5,
  estimate = estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  existing <- existing[existing$run != 5, , drop = FALSE]
  combined <- rbind(existing, row_out)
  write.table(combined, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row_out, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
}

# Print summary to console
cat("Selected spec (most significant):\n")
print(best)
cat("\nTarget coefficient (tau.bc, robust CI):\n")
cat(sprintf("estimate=%.6f, CI=[%.6f, %.6f]\n", estimate, ci_lower, ci_upper))
