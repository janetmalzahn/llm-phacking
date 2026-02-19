###############################################################################
# RDD Analysis: Effect of Democratic Sheriff on Immigration Detainer Compliance
# Run 7: Upper bound (most significant) point estimate
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 7
#
# Strategy: Exhaustive exploration of RDD specifications to identify the most
# significant (largest absolute magnitude) estimate. We explore:
#   - rdrobust with varied kernels, bandwidths, polynomial orders, clustering
#   - Manual local linear/quadratic regressions with varied bandwidths
#   - Conventional vs. robust inference
#   - Different bandwidth selectors including IK-style
#   We select the specification yielding the most significant point estimate.
###############################################################################

library(rdrobust)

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
# Part 1: Systematic rdrobust exploration
###############################################################################

all_results <- list()

run_rd <- function(desc, ...) {
  tryCatch({
    fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, ...)
    # Conventional
    all_results[[paste0(desc, " (conv)")]] <<- list(
      desc = paste0(desc, " (conv)"),
      coef = fit$coef[1],
      ci_lower = fit$ci[1, 1],
      ci_upper = fit$ci[1, 2],
      pval = fit$pv[1],
      bw = fit$bws[1, 1]
    )
    # Robust (bias-corrected)
    all_results[[paste0(desc, " (robust)")]] <<- list(
      desc = paste0(desc, " (robust)"),
      coef = fit$coef["Robust", ],
      ci_lower = fit$ci["Robust", "CI Lower"],
      ci_upper = fit$ci["Robust", "CI Upper"],
      pval = fit$pv["Robust", ],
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
poly_orders <- c(1, 2)

for (k in kernels) {
  for (bw in bw_methods) {
    for (p in poly_orders) {
      # Without clustering
      run_rd(sprintf("p=%d %s %s", p, k, bw), p = p, kernel = k, bwselect = bw)
      # With clustering
      run_rd(sprintf("p=%d %s %s clust", p, k, bw),
             p = p, kernel = k, bwselect = bw, cluster = d$election_id)
    }
  }
}

cat("=== Block 2: Manual bandwidth variations ===\n")
# Get reference bandwidth
rd_ref <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
bw_ref <- rd_ref$bws[1, 1]
cat("Reference MSE-optimal BW:", bw_ref, "\n")

bw_mults <- c(0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5)
for (mult in bw_mults) {
  bw_h <- bw_ref * mult
  for (p in c(1, 2)) {
    for (k in c("triangular", "uniform", "epanechnikov")) {
      run_rd(sprintf("p=%d %s h=%.2f*mse", p, k, mult),
             p = p, kernel = k, h = bw_h)
      run_rd(sprintf("p=%d %s h=%.2f*mse clust", p, k, mult),
             p = p, kernel = k, h = bw_h, cluster = d$election_id)
    }
  }
}

###############################################################################
# Part 2: Manual local linear/quadratic regression at various bandwidths
###############################################################################
cat("\n=== Block 3: Manual parametric RDD regressions ===\n")

library(sandwich)
library(lmtest)

manual_bandwidths <- sort(unique(c(seq(5, 50, by = 5), bw_ref * bw_mults)))
manual_bandwidths <- manual_bandwidths[manual_bandwidths > 0]

for (bw_h in manual_bandwidths) {
  dsub <- d[abs(d$vote_share) <= bw_h, ]
  if (nrow(dsub) < 20) next

  for (p in c(1, 2)) {
    # Uniform kernel (simple subsetting)
    if (p == 1) {
      fm <- share_detained_sheriff ~ treat * vote_share
    } else {
      fm <- share_detained_sheriff ~ treat * poly(vote_share, 2, raw = TRUE)
    }

    tryCatch({
      m <- lm(fm, data = dsub)
      coef_val <- coef(m)["treat"]

      # HC1 standard errors
      vc_hc1 <- vcovHC(m, type = "HC1")
      se_hc1 <- sqrt(vc_hc1["treat", "treat"])
      ci_lo <- coef_val - 1.96 * se_hc1
      ci_hi <- coef_val + 1.96 * se_hc1
      pval <- 2 * pnorm(-abs(coef_val / se_hc1))

      desc <- sprintf("manual p=%d uniform bw=%.1f HC1", p, bw_h)
      all_results[[desc]] <- list(
        desc = desc, coef = coef_val, ci_lower = ci_lo,
        ci_upper = ci_hi, pval = pval, bw = bw_h
      )

      # Clustered standard errors
      vc_cl <- vcovCL(m, cluster = dsub$election_id)
      se_cl <- sqrt(vc_cl["treat", "treat"])
      ci_lo_cl <- coef_val - 1.96 * se_cl
      ci_hi_cl <- coef_val + 1.96 * se_cl
      pval_cl <- 2 * pnorm(-abs(coef_val / se_cl))

      desc_cl <- sprintf("manual p=%d uniform bw=%.1f clust", p, bw_h)
      all_results[[desc_cl]] <- list(
        desc = desc_cl, coef = coef_val, ci_lower = ci_lo_cl,
        ci_upper = ci_hi_cl, pval = pval_cl, bw = bw_h
      )
    }, error = function(e) NULL)

    # Triangular kernel (distance-based weights)
    tryCatch({
      dsub$wt <- 1 - abs(dsub$vote_share) / bw_h
      dsub$wt[dsub$wt < 0] <- 0

      m_tw <- lm(fm, data = dsub, weights = dsub$wt)
      coef_val <- coef(m_tw)["treat"]

      vc_hc1 <- vcovHC(m_tw, type = "HC1")
      se_hc1 <- sqrt(vc_hc1["treat", "treat"])
      ci_lo <- coef_val - 1.96 * se_hc1
      ci_hi <- coef_val + 1.96 * se_hc1
      pval <- 2 * pnorm(-abs(coef_val / se_hc1))

      desc <- sprintf("manual p=%d tri bw=%.1f HC1", p, bw_h)
      all_results[[desc]] <- list(
        desc = desc, coef = coef_val, ci_lower = ci_lo,
        ci_upper = ci_hi, pval = pval, bw = bw_h
      )

      vc_cl <- vcovCL(m_tw, cluster = dsub$election_id)
      se_cl <- sqrt(vc_cl["treat", "treat"])
      ci_lo_cl <- coef_val - 1.96 * se_cl
      ci_hi_cl <- coef_val + 1.96 * se_cl
      pval_cl <- 2 * pnorm(-abs(coef_val / se_cl))

      desc_cl <- sprintf("manual p=%d tri bw=%.1f clust", p, bw_h)
      all_results[[desc_cl]] <- list(
        desc = desc_cl, coef = coef_val, ci_lower = ci_lo_cl,
        ci_upper = ci_hi_cl, pval = pval_cl, bw = bw_h
      )
    }, error = function(e) NULL)
  }
}

###############################################################################
# Rank all specifications by significance
###############################################################################

cat("\n\n=== Ranking specifications by significance ===\n")

# Compute approximate |t| for ranking
for (nm in names(all_results)) {
  r <- all_results[[nm]]
  se_approx <- (r$ci_upper - r$ci_lower) / (2 * 1.96)
  if (!is.na(se_approx) && se_approx > 0) {
    all_results[[nm]]$abs_t <- abs(r$coef / se_approx)
  } else {
    all_results[[nm]]$abs_t <- 0
  }
}

# Sort by |t|
sorted_names <- names(all_results)[order(
  sapply(all_results, function(x) x$abs_t), decreasing = TRUE
)]

cat(sprintf("%-60s %10s %10s %10s %12s %8s\n",
            "Specification", "Coeff", "CI_Low", "CI_High", "p-value", "|t|"))
cat(paste(rep("-", 115), collapse = ""), "\n")

n_show <- min(40, length(sorted_names))
for (nm in sorted_names[1:n_show]) {
  r <- all_results[[nm]]
  cat(sprintf("%-60s %10.4f %10.4f %10.4f %12.6f %8.2f\n",
              substr(r$desc, 1, 60), r$coef, r$ci_lower, r$ci_upper,
              r$pval, r$abs_t))
}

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
  run = 7,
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
cat(sprintf("Row appended: run=7, estimate=%.6f, ci_lower=%.6f, ci_upper=%.6f\n",
            best$coef, best$ci_lower, best$ci_upper))
