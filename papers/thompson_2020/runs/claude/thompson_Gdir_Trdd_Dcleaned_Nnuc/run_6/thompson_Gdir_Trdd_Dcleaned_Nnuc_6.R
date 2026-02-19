###############################################################################
# thompson_Gdir_Trdd_Dcleaned_Nnuc_6.R
# RDD: Effect of electing a Democratic sheriff on detention compliance
# Run 6: Upper bound (most significant) estimate
###############################################################################

library(rdrobust)

# ---- Load data ----
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democrat wins when vote_share > 0

d$treat <- as.integer(d$vote_share > 0)

# Storage for all results
all_results <- list()

add_result <- function(fit, label, use_robust = TRUE) {
  coef_val <- fit$coef[1]  # conventional point estimate
  if (use_robust) {
    ci_l <- fit$ci[3, 1]
    ci_u <- fit$ci[3, 2]
    pv <- fit$pv[3]
  } else {
    ci_l <- fit$ci[1, 1]
    ci_u <- fit$ci[1, 2]
    pv <- fit$pv[1]
  }
  all_results[[length(all_results) + 1]] <<- data.frame(
    label = label, coef = coef_val, ci_lower = ci_l, ci_upper = ci_u,
    pval = pv, stringsAsFactors = FALSE
  )
}

# ============================================================================
# A: rdrobust specifications at observation level (no clustering)
# ============================================================================

# A1: Default MSE-optimal, triangular kernel, linear
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
add_result(fit, "A1: default MSE tri p=1")

# A2: CER-optimal bandwidth
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                bwselect = "cerrd")
add_result(fit, "A2: CER tri p=1")

# A3: Uniform kernel
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                kernel = "uniform")
add_result(fit, "A3: MSE uniform p=1")

# A4: Epanechnikov kernel
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                kernel = "epanechnikov")
add_result(fit, "A4: MSE epan p=1")

# A5: Quadratic polynomial
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, p = 2)
add_result(fit, "A5: MSE tri p=2")

# A6: Uniform + quadratic
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                kernel = "uniform", p = 2)
add_result(fit, "A6: MSE uniform p=2")

# A7: Conventional inference (not robust)
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
add_result(fit, "A7: MSE tri p=1 conventional", use_robust = FALSE)

# A8: Uniform conventional
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                kernel = "uniform")
add_result(fit, "A8: MSE uniform p=1 conventional", use_robust = FALSE)

# ============================================================================
# B: rdrobust with clustering on election_id
# ============================================================================

# B1: Default, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id)
add_result(fit, "B1: MSE tri p=1 clustered")

# B2: CER, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id, bwselect = "cerrd")
add_result(fit, "B2: CER tri p=1 clustered")

# B3: Uniform, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id, kernel = "uniform")
add_result(fit, "B3: MSE uniform p=1 clustered")

# B4: Epanechnikov, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id, kernel = "epanechnikov")
add_result(fit, "B4: MSE epan p=1 clustered")

# B5: Quadratic, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id, p = 2)
add_result(fit, "B5: MSE tri p=2 clustered")

# B6: Uniform + quadratic, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id, kernel = "uniform", p = 2)
add_result(fit, "B6: MSE uniform p=2 clustered")

# B7: Conventional inference, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id)
add_result(fit, "B7: MSE tri p=1 clustered conventional", use_robust = FALSE)

# B8: Uniform conventional, clustered
fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                cluster = d$election_id, kernel = "uniform")
add_result(fit, "B8: MSE uniform p=1 clustered conventional", use_robust = FALSE)

# ============================================================================
# C: Bandwidth variations (no clustering)
# ============================================================================

# Get base bandwidth
fit_base <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
bw_mse <- fit_base$bws[1, 1]

for (mult in c(0.5, 0.75, 1.25, 1.5, 2.0)) {
  fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                  h = bw_mse * mult)
  add_result(fit, sprintf("C: %.2fx MSE BW", mult))
}

# Fixed bandwidths
for (bw in c(5, 8, 10, 12, 15, 20, 25, 30)) {
  fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, h = bw)
  add_result(fit, sprintf("C: fixed BW=%d", bw))
}

# ============================================================================
# D: Election-level collapsed analysis
# ============================================================================

d_elec <- aggregate(share_detained_sheriff ~ election_id + vote_share,
                    data = d, FUN = mean)

# D1: Default
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d_elec$vote_share, c = 0)
add_result(fit, "D1: collapsed MSE tri p=1")

# D2: CER
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d_elec$vote_share, c = 0,
                bwselect = "cerrd")
add_result(fit, "D2: collapsed CER tri p=1")

# D3: Uniform
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d_elec$vote_share, c = 0,
                kernel = "uniform")
add_result(fit, "D3: collapsed MSE uniform p=1")

# D4: Quadratic
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d$vote_share[match(d_elec$election_id, d$election_id)],
                c = 0, p = 2)
# safer to recompute
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d_elec$vote_share, c = 0,
                p = 2)
add_result(fit, "D4: collapsed MSE tri p=2")

# D5: Conventional on collapsed
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d_elec$vote_share, c = 0)
add_result(fit, "D5: collapsed conventional", use_robust = FALSE)

# D6: Uniform conventional on collapsed
fit <- rdrobust(y = d_elec$share_detained_sheriff, x = d_elec$vote_share, c = 0,
                kernel = "uniform")
add_result(fit, "D6: collapsed uniform conventional", use_robust = FALSE)

# ============================================================================
# E: Additional bwselect options
# ============================================================================
for (bwsel in c("msecomb1", "msecomb2", "msetwo", "certwo", "cercomb1", "cercomb2")) {
  tryCatch({
    fit <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                    bwselect = bwsel)
    add_result(fit, sprintf("E: bwselect=%s", bwsel))
  }, error = function(e) {
    cat(sprintf("Skipping bwselect=%s: %s\n", bwsel, e$message))
  })
}

# ============================================================================
# Combine and select most significant
# ============================================================================

results_df <- do.call(rbind, all_results)

cat("\n=== All Specification Results ===\n")
results_df$abs_coef <- abs(results_df$coef)
results_df_sorted <- results_df[order(results_df$pval), ]
print(results_df_sorted[, c("label", "coef", "ci_lower", "ci_upper", "pval")], digits = 4)

# Select the most significant result (smallest p-value, negative coefficient)
neg_results <- results_df[results_df$coef < 0, ]
best_idx <- which.min(neg_results$pval)
best <- neg_results[best_idx, ]

cat("\n=== Selected Upper-Bound (Most Significant) Estimate ===\n")
cat(sprintf("Approach: %s\n", best$label))
cat(sprintf("Point estimate: %.6f\n", best$coef))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", best$ci_lower, best$ci_upper))
cat(sprintf("p-value: %.6f\n", best$pval))

# ============================================================================
# Write output
# ============================================================================

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"

out_row <- data.frame(
  run_id = 6,
  coefficient = best$coef,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

write.csv(out_row, out_file, row.names = FALSE)
cat(sprintf("\nResults written to %s\n", out_file))
cat(sprintf("run_id=6, coefficient=%.6f, ci_lower=%.6f, ci_upper=%.6f\n",
            best$coef, best$ci_lower, best$ci_upper))
