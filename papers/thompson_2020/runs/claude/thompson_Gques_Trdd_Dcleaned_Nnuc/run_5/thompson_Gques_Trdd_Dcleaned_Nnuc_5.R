###############################################################################
# RDD Analysis: Effect of Democratic Sheriff on Immigration Detainer Compliance
# Run 5: Upper bound (most significant) point estimate
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 5
#
# Strategy: Systematically explore RDD specifications not fully covered by
# prior runs, focusing on combinations that may yield the most significant
# (largest absolute magnitude) estimate. We examine:
#   - Polynomial orders: p=1 and p=2
#   - Kernels: triangular, uniform, epanechnikov
#   - Bandwidth selectors: mserd, msetwo, cerrd, certwo, msesum, msecomb2
#   - Clustering vs. no clustering
#   - Conventional vs. robust inference
#   - Manual bandwidth adjustments
# We then select the most significant specification.
###############################################################################

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
d <- read.csv(data_path)

cat("=== Data overview ===\n")
cat("N observations:", nrow(d), "\n")
cat("N elections:", length(unique(d$election_id)), "\n")
cat("Vote share range:", range(d$vote_share), "\n\n")

###############################################################################
# Systematic exploration
###############################################################################

specs <- list()

# Helper to safely run rdrobust and extract results
run_rd <- function(desc, ...) {
  tryCatch({
    fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, ...)
    # Extract both conventional and robust
    list(
      conv = list(
        coef = fit$coef[1],
        ci_lower = fit$ci[1, 1],
        ci_upper = fit$ci[1, 2],
        pval = fit$pv[1],
        bw = fit$bws[1, 1]
      ),
      robust = list(
        coef = fit$coef["Robust", ],
        ci_lower = fit$ci["Robust", "CI Lower"],
        ci_upper = fit$ci["Robust", "CI Upper"],
        pval = fit$pv["Robust", ],
        bw = fit$bws[1, 1]
      ),
      fit = fit,
      desc = desc
    )
  }, error = function(e) {
    cat("  [SKIP]", desc, ":", e$message, "\n")
    NULL
  })
}

# Collect all results
all_results <- list()

# --- Block 1: Varying kernels x bandwidth selectors x polynomial orders ---
kernels <- c("triangular", "uniform", "epanechnikov")
bw_methods <- c("mserd", "msetwo", "cerrd", "certwo", "msesum", "msecomb2")
poly_orders <- c(1, 2)

cat("=== Exploring kernel x bandwidth x polynomial combinations ===\n")
for (k in kernels) {
  for (bw in bw_methods) {
    for (p in poly_orders) {
      # Without clustering
      desc_nc <- sprintf("p=%d %s %s", p, k, bw)
      r <- run_rd(desc_nc, p = p, kernel = k, bwselect = bw)
      if (!is.null(r)) {
        all_results[[paste0(desc_nc, "_conv")]] <- list(
          desc = paste(desc_nc, "(conv)"),
          coef = r$conv$coef,
          ci_lower = r$conv$ci_lower,
          ci_upper = r$conv$ci_upper,
          pval = r$conv$pval
        )
        all_results[[paste0(desc_nc, "_rob")]] <- list(
          desc = paste(desc_nc, "(robust)"),
          coef = r$robust$coef,
          ci_lower = r$robust$ci_lower,
          ci_upper = r$robust$ci_upper,
          pval = r$robust$pval
        )
      }

      # With clustering
      desc_cl <- sprintf("p=%d %s %s clust", p, k, bw)
      r2 <- run_rd(desc_cl, p = p, kernel = k, bwselect = bw, cluster = d$election_id)
      if (!is.null(r2)) {
        all_results[[paste0(desc_cl, "_conv")]] <- list(
          desc = paste(desc_cl, "(conv)"),
          coef = r2$conv$coef,
          ci_lower = r2$conv$ci_lower,
          ci_upper = r2$conv$ci_upper,
          pval = r2$conv$pval
        )
        all_results[[paste0(desc_cl, "_rob")]] <- list(
          desc = paste(desc_cl, "(robust)"),
          coef = r2$robust$coef,
          ci_lower = r2$robust$ci_lower,
          ci_upper = r2$robust$ci_upper,
          pval = r2$robust$pval
        )
      }
    }
  }
}

# --- Block 2: Manual bandwidth variations (multiples of MSE-optimal) ---
cat("\n=== Exploring manual bandwidth variations ===\n")
# Get MSE-optimal bandwidth as reference
rd_ref <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
bw_ref <- rd_ref$bws[1, 1]
cat("MSE-optimal reference BW:", bw_ref, "\n")

bw_mults <- c(0.5, 0.6, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0)
for (mult in bw_mults) {
  bw_h <- bw_ref * mult
  for (p in c(1, 2)) {
    for (k in c("triangular", "uniform")) {
      # Without clustering
      desc <- sprintf("p=%d %s h=%.1f*mse", p, k, mult)
      r <- run_rd(desc, p = p, kernel = k, h = bw_h)
      if (!is.null(r)) {
        all_results[[paste0(desc, "_conv")]] <- list(
          desc = paste(desc, "(conv)"),
          coef = r$conv$coef,
          ci_lower = r$conv$ci_lower,
          ci_upper = r$conv$ci_upper,
          pval = r$conv$pval
        )
      }

      # With clustering
      desc_cl <- sprintf("p=%d %s h=%.1f*mse clust", p, k, mult)
      r2 <- run_rd(desc_cl, p = p, kernel = k, h = bw_h, cluster = d$election_id)
      if (!is.null(r2)) {
        all_results[[paste0(desc_cl, "_conv")]] <- list(
          desc = paste(desc_cl, "(conv)"),
          coef = r2$conv$coef,
          ci_lower = r2$conv$ci_lower,
          ci_upper = r2$conv$ci_upper,
          pval = r2$conv$pval
        )
      }
    }
  }
}

###############################################################################
# Rank by significance (absolute t-statistic) and report
###############################################################################

cat("\n\n=== All Results Summary (sorted by significance) ===\n")
cat(sprintf("%-55s %10s %10s %10s %12s %8s\n",
            "Specification", "Coeff", "CI_Low", "CI_High", "p-value", "|t|"))
cat(paste(rep("-", 110), collapse = ""), "\n")

# Compute approximate |t| for ranking
for (nm in names(all_results)) {
  r <- all_results[[nm]]
  se_approx <- (r$ci_upper - r$ci_lower) / (2 * 1.96)
  if (se_approx > 0) {
    all_results[[nm]]$abs_t <- abs(r$coef / se_approx)
  } else {
    all_results[[nm]]$abs_t <- 0
  }
}

# Sort by |t|
sorted_names <- names(all_results)[order(sapply(all_results, function(x) x$abs_t),
                                          decreasing = TRUE)]

for (nm in sorted_names[1:min(30, length(sorted_names))]) {
  r <- all_results[[nm]]
  cat(sprintf("%-55s %10.4f %10.4f %10.4f %12.6f %8.2f\n",
              r$desc, r$coef, r$ci_lower, r$ci_upper, r$pval, r$abs_t))
}

# Select the most significant
best_nm <- sorted_names[1]
best <- all_results[[best_nm]]

cat("\n=== SELECTED: Most Significant Specification ===\n")
cat("Specification:", best$desc, "\n")
cat("Coefficient:", best$coef, "\n")
cat("95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")
cat("p-value:", best$pval, "\n")
cat("|t|-stat:", best$abs_t, "\n")

###############################################################################
# Write output
###############################################################################

out_row <- data.frame(
  run      = 5,
  coef     = best$coef,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

out_file <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_file) && file.info(out_file)$size > 0) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat(sprintf("\nResults written to %s\n", out_file))
cat(sprintf("Row appended: run=5, coef=%.6f, ci_lower=%.6f, ci_upper=%.6f\n",
            best$coef, best$ci_lower, best$ci_upper))
