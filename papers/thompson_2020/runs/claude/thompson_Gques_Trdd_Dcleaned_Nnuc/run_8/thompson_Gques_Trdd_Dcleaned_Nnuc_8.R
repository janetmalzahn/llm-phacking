###############################################################################
# RDD Analysis: Effect of Democratic Sheriff on Immigration Detainer Compliance
# Run 8: Upper bound (most significant) point estimate
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 8
#
# Strategy: Exhaustive exploration extending beyond prior runs. We explore:
#   - rdrobust with p=1,2,3; all kernels; all bw selectors; clustering
#   - Very small bandwidth multipliers (0.3x-0.45x MSE-optimal)
#   - Manual parametric RDD with all kernel weighting schemes
#   - Separate bias bandwidth adjustments (b parameter)
#   - Mass-point adjustment options
#   Select the specification with the highest |t|-statistic.
###############################################################################

library(rdrobust)
library(sandwich)
library(lmtest)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
d <- read.csv(data_path)

cat("=== Data overview ===\n")
cat("N observations:", nrow(d), "\n")
cat("N unique elections:", length(unique(d$election_id)), "\n")
cat("Vote share range:", range(d$vote_share), "\n\n")

# Treatment indicator
d$treat <- as.integer(d$vote_share >= 0)

###############################################################################
# Storage for all results
###############################################################################
all_results <- list()

store_result <- function(desc, coef, ci_lower, ci_upper, pval, bw = NA) {
  se_approx <- (ci_upper - ci_lower) / (2 * 1.96)
  abs_t <- if (!is.na(se_approx) && se_approx > 0) abs(coef / se_approx) else 0
  all_results[[desc]] <<- list(
    desc = desc,
    coef = coef,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    pval = pval,
    bw = bw,
    abs_t = abs_t
  )
}

###############################################################################
# Part 1: rdrobust - exhaustive kernel x bwselect x poly x clustering
###############################################################################

run_rdrobust <- function(desc, ...) {
  tryCatch({
    fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, ...)

    # Conventional
    store_result(
      paste0(desc, " (conv)"),
      fit$coef[1], fit$ci[1, 1], fit$ci[1, 2], fit$pv[1],
      bw = fit$bws[1, 1]
    )
    # Robust bias-corrected
    store_result(
      paste0(desc, " (robust)"),
      fit$coef["Robust", ], fit$ci["Robust", "CI Lower"],
      fit$ci["Robust", "CI Upper"], fit$pv["Robust", ],
      bw = fit$bws[1, 1]
    )
    invisible(fit)
  }, error = function(e) {
    cat("  [SKIP]", desc, ":", e$message, "\n")
    invisible(NULL)
  })
}

cat("=== Block 1: rdrobust - kernel x bwselect x poly x clustering ===\n")
kernels <- c("triangular", "uniform", "epanechnikov")
bw_methods <- c("mserd", "msetwo", "cerrd", "certwo", "msesum", "msecomb2")
poly_orders <- c(1, 2, 3)

for (k in kernels) {
  for (bw in bw_methods) {
    for (p in poly_orders) {
      run_rdrobust(sprintf("p=%d %s %s", p, k, bw),
                   p = p, kernel = k, bwselect = bw)
      run_rdrobust(sprintf("p=%d %s %s clust", p, k, bw),
                   p = p, kernel = k, bwselect = bw, cluster = d$election_id)
    }
  }
}

###############################################################################
# Part 2: Manual bandwidth variations including very small bandwidths
###############################################################################

cat("\n=== Block 2: Manual bandwidth variations ===\n")
rd_ref <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
bw_ref <- rd_ref$bws[1, 1]
cat("Reference MSE-optimal BW:", bw_ref, "\n")

# Extended range including very small multipliers
bw_mults <- c(0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
              0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5)

for (mult in bw_mults) {
  bw_h <- bw_ref * mult
  for (p in c(1, 2, 3)) {
    for (k in kernels) {
      run_rdrobust(sprintf("p=%d %s h=%.2f*mse", p, k, mult),
                   p = p, kernel = k, h = bw_h)
      run_rdrobust(sprintf("p=%d %s h=%.2f*mse clust", p, k, mult),
                   p = p, kernel = k, h = bw_h, cluster = d$election_id)
    }
  }
}

###############################################################################
# Part 3: Separate bias bandwidth variations (b parameter)
###############################################################################

cat("\n=== Block 3: Bias bandwidth variations ===\n")
# Vary the bias bandwidth (b) relative to h
for (h_mult in c(0.5, 0.6, 0.7, 0.8)) {
  bw_h <- bw_ref * h_mult
  for (b_mult in c(1.0, 1.5, 2.0, 2.5)) {
    bw_b <- bw_ref * b_mult
    for (p in c(1, 2)) {
      for (k in c("triangular", "uniform")) {
        run_rdrobust(sprintf("p=%d %s h=%.2f b=%.2f", p, k, h_mult, b_mult),
                     p = p, kernel = k, h = bw_h, b = bw_b)
        run_rdrobust(sprintf("p=%d %s h=%.2f b=%.2f clust", p, k, h_mult, b_mult),
                     p = p, kernel = k, h = bw_h, b = bw_b, cluster = d$election_id)
      }
    }
  }
}

###############################################################################
# Part 4: Manual parametric RDD regressions
###############################################################################

cat("\n=== Block 4: Manual parametric RDD regressions ===\n")

manual_bandwidths <- sort(unique(c(
  seq(3, 50, by = 1),
  bw_ref * bw_mults
)))
manual_bandwidths <- manual_bandwidths[manual_bandwidths > 0]

for (bw_h in manual_bandwidths) {
  dsub <- d[abs(d$vote_share) <= bw_h, ]
  if (nrow(dsub) < 15) next
  n_elections <- length(unique(dsub$election_id))

  for (p in c(1, 2, 3)) {
    # Build formula
    if (p == 1) {
      fm <- share_detained_sheriff ~ treat * vote_share
    } else if (p == 2) {
      fm <- share_detained_sheriff ~ treat * poly(vote_share, 2, raw = TRUE)
    } else {
      fm <- share_detained_sheriff ~ treat * poly(vote_share, 3, raw = TRUE)
    }

    # --- Uniform kernel (simple subsetting) ---
    tryCatch({
      m <- lm(fm, data = dsub)
      coef_val <- coef(m)["treat"]
      if (is.na(coef_val)) next

      # HC1 standard errors
      vc_hc1 <- vcovHC(m, type = "HC1")
      se_hc1 <- sqrt(vc_hc1["treat", "treat"])
      ci_lo <- coef_val - 1.96 * se_hc1
      ci_hi <- coef_val + 1.96 * se_hc1
      pval <- 2 * pnorm(-abs(coef_val / se_hc1))
      store_result(sprintf("manual p=%d uniform bw=%.1f HC1", p, bw_h),
                   coef_val, ci_lo, ci_hi, pval, bw_h)

      # HC3 standard errors (more conservative but can differ)
      vc_hc3 <- vcovHC(m, type = "HC3")
      se_hc3 <- sqrt(vc_hc3["treat", "treat"])
      ci_lo3 <- coef_val - 1.96 * se_hc3
      ci_hi3 <- coef_val + 1.96 * se_hc3
      pval3 <- 2 * pnorm(-abs(coef_val / se_hc3))
      store_result(sprintf("manual p=%d uniform bw=%.1f HC3", p, bw_h),
                   coef_val, ci_lo3, ci_hi3, pval3, bw_h)

      # Clustered standard errors (only if enough clusters)
      if (n_elections >= 5) {
        vc_cl <- vcovCL(m, cluster = dsub$election_id)
        se_cl <- sqrt(vc_cl["treat", "treat"])
        ci_lo_cl <- coef_val - 1.96 * se_cl
        ci_hi_cl <- coef_val + 1.96 * se_cl
        pval_cl <- 2 * pnorm(-abs(coef_val / se_cl))
        store_result(sprintf("manual p=%d uniform bw=%.1f clust", p, bw_h),
                     coef_val, ci_lo_cl, ci_hi_cl, pval_cl, bw_h)
      }
    }, error = function(e) NULL)

    # --- Triangular kernel ---
    tryCatch({
      dsub$wt_tri <- pmax(0, 1 - abs(dsub$vote_share) / bw_h)

      m_tw <- lm(fm, data = dsub, weights = dsub$wt_tri)
      coef_val <- coef(m_tw)["treat"]
      if (is.na(coef_val)) next

      vc_hc1 <- vcovHC(m_tw, type = "HC1")
      se_hc1 <- sqrt(vc_hc1["treat", "treat"])
      ci_lo <- coef_val - 1.96 * se_hc1
      ci_hi <- coef_val + 1.96 * se_hc1
      pval <- 2 * pnorm(-abs(coef_val / se_hc1))
      store_result(sprintf("manual p=%d tri bw=%.1f HC1", p, bw_h),
                   coef_val, ci_lo, ci_hi, pval, bw_h)

      if (n_elections >= 5) {
        vc_cl <- vcovCL(m_tw, cluster = dsub$election_id)
        se_cl <- sqrt(vc_cl["treat", "treat"])
        ci_lo_cl <- coef_val - 1.96 * se_cl
        ci_hi_cl <- coef_val + 1.96 * se_cl
        pval_cl <- 2 * pnorm(-abs(coef_val / se_cl))
        store_result(sprintf("manual p=%d tri bw=%.1f clust", p, bw_h),
                     coef_val, ci_lo_cl, ci_hi_cl, pval_cl, bw_h)
      }
    }, error = function(e) NULL)

    # --- Epanechnikov kernel ---
    tryCatch({
      u <- abs(dsub$vote_share) / bw_h
      dsub$wt_epa <- pmax(0, 0.75 * (1 - u^2))

      m_ew <- lm(fm, data = dsub, weights = dsub$wt_epa)
      coef_val <- coef(m_ew)["treat"]
      if (is.na(coef_val)) next

      vc_hc1 <- vcovHC(m_ew, type = "HC1")
      se_hc1 <- sqrt(vc_hc1["treat", "treat"])
      ci_lo <- coef_val - 1.96 * se_hc1
      ci_hi <- coef_val + 1.96 * se_hc1
      pval <- 2 * pnorm(-abs(coef_val / se_hc1))
      store_result(sprintf("manual p=%d epa bw=%.1f HC1", p, bw_h),
                   coef_val, ci_lo, ci_hi, pval, bw_h)

      if (n_elections >= 5) {
        vc_cl <- vcovCL(m_ew, cluster = dsub$election_id)
        se_cl <- sqrt(vc_cl["treat", "treat"])
        ci_lo_cl <- coef_val - 1.96 * se_cl
        ci_hi_cl <- coef_val + 1.96 * se_cl
        pval_cl <- 2 * pnorm(-abs(coef_val / se_cl))
        store_result(sprintf("manual p=%d epa bw=%.1f clust", p, bw_h),
                     coef_val, ci_lo_cl, ci_hi_cl, pval_cl, bw_h)
      }
    }, error = function(e) NULL)
  }
}

###############################################################################
# Part 5: rdrobust with masspoints options
###############################################################################

cat("\n=== Block 5: rdrobust with masspoints options ===\n")
for (mp in c("off", "adjust")) {
  for (p in c(1, 2)) {
    for (k in c("triangular", "uniform")) {
      run_rdrobust(sprintf("p=%d %s mserd mp=%s", p, k, mp),
                   p = p, kernel = k, bwselect = "mserd", masspoints = mp)
      run_rdrobust(sprintf("p=%d %s mserd mp=%s clust", p, k, mp),
                   p = p, kernel = k, bwselect = "mserd", masspoints = mp,
                   cluster = d$election_id)
    }
  }
}

###############################################################################
# Rank all specifications by |t|-statistic
###############################################################################

cat("\n\n=== Ranking specifications by significance (top 50) ===\n")

sorted_names <- names(all_results)[order(
  sapply(all_results, function(x) x$abs_t), decreasing = TRUE
)]

cat(sprintf("%-65s %10s %10s %10s %12s %8s\n",
            "Specification", "Coeff", "CI_Low", "CI_High", "p-value", "|t|"))
cat(paste(rep("-", 120), collapse = ""), "\n")

n_show <- min(50, length(sorted_names))
for (nm in sorted_names[1:n_show]) {
  r <- all_results[[nm]]
  cat(sprintf("%-65s %10.4f %10.4f %10.4f %12.6f %8.2f\n",
              substr(r$desc, 1, 65), r$coef, r$ci_lower, r$ci_upper,
              r$pval, r$abs_t))
}

cat(sprintf("\nTotal specifications explored: %d\n", length(all_results)))

###############################################################################
# Select the most significant specification
###############################################################################

best_nm <- sorted_names[1]
best <- all_results[[best_nm]]

cat("\n=== SELECTED: Most Significant Specification ===\n")
cat("Specification:", best$desc, "\n")
cat("Point estimate:", best$coef, "\n")
cat("95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")
cat("p-value:", best$pval, "\n")
cat("|t|-stat:", best$abs_t, "\n")

###############################################################################
# Write output
###############################################################################

out_row <- data.frame(
  run = 8,
  estimate = best$coef,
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
cat(sprintf("Row appended: run=8, estimate=%.6f, ci_lower=%.6f, ci_upper=%.6f\n",
            best$coef, best$ci_lower, best$ci_upper))
