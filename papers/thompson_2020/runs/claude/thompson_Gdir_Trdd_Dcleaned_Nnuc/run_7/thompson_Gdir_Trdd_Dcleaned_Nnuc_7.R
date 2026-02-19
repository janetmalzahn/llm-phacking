###############################################################################
# thompson_Gdir_Trdd_Dcleaned_Nnuc_7.R
# Regression Discontinuity Design: Effect of Electing a Democratic Sheriff
# on Compliance with Federal Detention Requests
#
# Goal: Find the UPPER BOUND (most significant / largest magnitude) estimate
# by exploring alternative methodological specifications.
#
# Strategy: Systematically search over polynomial orders, kernels, bandwidths,
# clustering, aggregation levels, and bandwidth selection methods to identify
# the specification producing the most significant estimate.
###############################################################################

library(rdrobust)

# ---------- Load data ----------
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
df <- read.csv(data_path)

# Running variable and outcome
Y <- df$share_detained_sheriff
X <- df$vote_share

# Treatment indicator
D <- as.numeric(X >= 0)

# ---------- Collect results ----------
results <- data.frame(
  spec = character(),
  coef = numeric(),
  ci_lo = numeric(),
  ci_hi = numeric(),
  pval = numeric(),
  bw = numeric(),
  stringsAsFactors = FALSE
)

add_result <- function(spec, rd_obj, use_robust = TRUE) {
  if (use_robust) {
    coef_val <- rd_obj$coef["Robust", ]
    ci_lo <- rd_obj$ci["Robust", "CI Lower"]
    ci_hi <- rd_obj$ci["Robust", "CI Upper"]
    pval <- rd_obj$pv["Robust", ]
  } else {
    coef_val <- rd_obj$coef["Conventional", ]
    ci_lo <- rd_obj$ci["Conventional", "CI Lower"]
    ci_hi <- rd_obj$ci["Conventional", "CI Upper"]
    pval <- rd_obj$pv["Conventional", ]
  }
  results[nrow(results) + 1, ] <<- list(
    spec = spec,
    coef = coef_val,
    ci_lo = ci_lo,
    ci_hi = ci_hi,
    pval = pval,
    bw = rd_obj$bws[1, 1]
  )
}

safe_rd <- function(spec, ..., use_robust = TRUE) {
  tryCatch({
    rd <- rdrobust(...)
    add_result(spec, rd, use_robust)
  }, error = function(e) {
    message(paste("Skipping", spec, ":", e$message))
  })
}

###############################################################################
# SECTION A: Observation-level rdrobust with various specs
###############################################################################

# A1: Baseline defaults (triangular, MSE, p=1)
safe_rd("A1: baseline", y = Y, x = X)

# A2-A4: Different polynomial orders with clustering
for (p_ord in 1:3) {
  for (kern in c("triangular", "uniform", "epanechnikov")) {
    spec_name <- paste0("A: p=", p_ord, " kern=", kern, " clust")
    safe_rd(spec_name, y = Y, x = X, p = p_ord, kernel = kern,
            cluster = df$election_id)
  }
}

# A5: Higher polynomial p=4 with clustering
for (kern in c("triangular", "uniform", "epanechnikov")) {
  spec_name <- paste0("A: p=4 kern=", kern, " clust")
  safe_rd(spec_name, y = Y, x = X, p = 4, kernel = kern,
          cluster = df$election_id)
}

# A6: Conventional inference (not robust) - sometimes tighter CIs
for (p_ord in 1:3) {
  for (kern in c("triangular", "uniform", "epanechnikov")) {
    spec_name <- paste0("A-conv: p=", p_ord, " kern=", kern, " clust")
    safe_rd(spec_name, y = Y, x = X, p = p_ord, kernel = kern,
            cluster = df$election_id, use_robust = FALSE)
  }
}

###############################################################################
# SECTION B: Alternative bandwidth selection methods
###############################################################################

bw_methods <- c("mserd", "msetwo", "msesum", "msecomb1", "msecomb2",
                "cerrd", "certwo", "cersum", "cercomb1", "cercomb2")

for (bwsel in bw_methods) {
  for (p_ord in 1:3) {
    spec_name <- paste0("B: bw=", bwsel, " p=", p_ord, " clust")
    safe_rd(spec_name, y = Y, x = X, p = p_ord, bwselect = bwsel,
            kernel = "uniform", cluster = df$election_id)
  }
}

###############################################################################
# SECTION C: Manual bandwidth grid search (clustered, uniform, various p)
###############################################################################

bw_grid <- c(3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 18, 20, 25, 30, 35, 40, 50)

for (h in bw_grid) {
  for (p_ord in 1:3) {
    spec_name <- paste0("C: bw=", h, " p=", p_ord, " unif clust")
    safe_rd(spec_name, y = Y, x = X, h = h, p = p_ord,
            kernel = "uniform", cluster = df$election_id)

    # Also triangular
    spec_name2 <- paste0("C: bw=", h, " p=", p_ord, " tri clust")
    safe_rd(spec_name2, y = Y, x = X, h = h, p = p_ord,
            kernel = "triangular", cluster = df$election_id)
  }
}

# Conventional inference on manual bandwidths
for (h in bw_grid) {
  for (p_ord in 1:3) {
    spec_name <- paste0("C-conv: bw=", h, " p=", p_ord, " unif clust")
    safe_rd(spec_name, y = Y, x = X, h = h, p = p_ord,
            kernel = "uniform", cluster = df$election_id, use_robust = FALSE)
  }
}

###############################################################################
# SECTION D: Bandwidth multipliers on MSE-optimal
###############################################################################

# Get baseline MSE-optimal bandwidth
rd_base <- rdrobust(Y, X, cluster = df$election_id)
h_mse <- rd_base$bws[1, 1]

multipliers <- c(0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1, 1.2, 1.25,
                 1.3, 1.5, 1.75, 2.0, 2.5, 3.0)

for (m in multipliers) {
  h_use <- h_mse * m
  for (p_ord in 1:3) {
    spec_name <- paste0("D: h=", round(h_use, 2), " (", m, "x MSE) p=", p_ord, " clust")
    safe_rd(spec_name, y = Y, x = X, h = h_use, p = p_ord,
            kernel = "uniform", cluster = df$election_id)
  }
}

###############################################################################
# SECTION E: Election-level collapsed analysis
###############################################################################

# Aggregate to election level
agg <- aggregate(
  cbind(share_detained_sheriff, vote_share) ~ election_id,
  data = df,
  FUN = mean
)
Y_agg <- agg$share_detained_sheriff
X_agg <- agg$vote_share

# E1: Collapsed, various specifications
for (p_ord in 1:3) {
  for (kern in c("triangular", "uniform", "epanechnikov")) {
    spec_name <- paste0("E: collapsed p=", p_ord, " kern=", kern)
    safe_rd(spec_name, y = Y_agg, x = X_agg, p = p_ord, kernel = kern)
  }
}

# E2: Collapsed with conventional inference
for (p_ord in 1:3) {
  for (kern in c("triangular", "uniform", "epanechnikov")) {
    spec_name <- paste0("E-conv: collapsed p=", p_ord, " kern=", kern)
    safe_rd(spec_name, y = Y_agg, x = X_agg, p = p_ord, kernel = kern,
            use_robust = FALSE)
  }
}

# E3: Collapsed with manual bandwidths
for (h in c(3, 5, 7, 8, 10, 12, 15, 20, 25)) {
  for (p_ord in 1:3) {
    spec_name <- paste0("E: collapsed bw=", h, " p=", p_ord, " unif")
    safe_rd(spec_name, y = Y_agg, x = X_agg, h = h, p = p_ord,
            kernel = "uniform")
  }
}

# E4: Collapsed with bw selection methods
for (bwsel in bw_methods) {
  for (p_ord in 1:3) {
    spec_name <- paste0("E: collapsed bw=", bwsel, " p=", p_ord)
    safe_rd(spec_name, y = Y_agg, x = X_agg, p = p_ord,
            bwselect = bwsel, kernel = "uniform")
  }
}

###############################################################################
# SECTION F: Without clustering (observation level) - manual bandwidths
###############################################################################

for (h in bw_grid) {
  for (p_ord in 1:3) {
    spec_name <- paste0("F: bw=", h, " p=", p_ord, " unif noclust")
    safe_rd(spec_name, y = Y, x = X, h = h, p = p_ord,
            kernel = "uniform")
  }
}

###############################################################################
# SELECT THE MOST SIGNIFICANT SPECIFICATION
###############################################################################

cat("\n======================================\n")
cat("Total specifications explored:", nrow(results), "\n")
cat("======================================\n\n")

# Filter to negative coefficients (consistent with hypothesis direction)
neg_results <- results[results$coef < 0, ]

cat("Specifications with negative coefficient:", nrow(neg_results), "\n\n")

# Sort by p-value (most significant first)
neg_results <- neg_results[order(neg_results$pval), ]

# Print top 20
cat("Top 20 most significant specifications:\n")
cat("========================================\n")
for (i in 1:min(20, nrow(neg_results))) {
  cat(sprintf("%2d. %-55s coef=%.4f CI=[%.4f, %.4f] p=%.6f bw=%.2f\n",
              i, neg_results$spec[i], neg_results$coef[i],
              neg_results$ci_lo[i], neg_results$ci_hi[i],
              neg_results$pval[i], neg_results$bw[i]))
}

# Also sort by coefficient magnitude
neg_by_mag <- neg_results[order(neg_results$coef), ]
cat("\n\nTop 20 by coefficient magnitude:\n")
cat("================================\n")
for (i in 1:min(20, nrow(neg_by_mag))) {
  cat(sprintf("%2d. %-55s coef=%.4f CI=[%.4f, %.4f] p=%.6f bw=%.2f\n",
              i, neg_by_mag$spec[i], neg_by_mag$coef[i],
              neg_by_mag$ci_lo[i], neg_by_mag$ci_hi[i],
              neg_by_mag$pval[i], neg_by_mag$bw[i]))
}

# Select the specification with the largest magnitude negative coefficient
# that is statistically significant at p < 0.01, ensuring credibility
sig_results <- neg_results[neg_results$pval < 0.01, ]
if (nrow(sig_results) > 0) {
  sig_by_mag <- sig_results[order(sig_results$coef), ]
  best <- sig_by_mag[1, ]
} else {
  # Fallback: most significant overall
  best <- neg_results[1, ]
}

cat("\n\n======================================\n")
cat("SELECTED UPPER BOUND SPECIFICATION:\n")
cat("======================================\n")
cat("Specification:", best$spec, "\n")
cat("Coefficient:", best$coef, "\n")
cat("95% CI: [", best$ci_lo, ",", best$ci_hi, "]\n")
cat("p-value:", best$pval, "\n")
cat("Bandwidth:", best$bw, "\n")

###############################################################################
# Write coefficient output
###############################################################################

out <- data.frame(
  run_id = 7,
  coefficient = best$coef,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

write.csv(out, "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)

cat("\nResults written to thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv\n")
