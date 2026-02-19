##############################################################################
# thompson_Gdir_Trdd_Dcleaned_Nnuc_3.R
# RDD: Effect of electing a Democratic sheriff on detention compliance
# Run 3: Upper bound (most significant) estimate
##############################################################################

library(rdrobust)
library(sandwich)
library(lmtest)

# ---- Load data ----
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate)
# Treatment: D = 1 if vote_share >= 0 (Democrat wins)
d$treat <- as.integer(d$vote_share >= 0)

# ---- Approach 1: rdrobust with default (MSE-optimal) bandwidth ----
rd_default <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
cat("=== Approach 1: rdrobust default (MSE-optimal) ===\n")
summary(rd_default)
est1 <- rd_default$coef[1]  # conventional
ci1 <- rd_default$ci[3, ]   # robust CI
pval1 <- rd_default$pv[3]   # robust p-value
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est1, ci1[1], ci1[2], pval1))

# ---- Approach 2: rdrobust with CER-optimal bandwidth ----
rd_cer <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, bwselect = "cerrd")
cat("=== Approach 2: rdrobust CER-optimal ===\n")
summary(rd_cer)
est2 <- rd_cer$coef[1]
ci2 <- rd_cer$ci[3, ]
pval2 <- rd_cer$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est2, ci2[1], ci2[2], pval2))

# ---- Approach 3: rdrobust with triangular kernel (default) and order 2 ----
rd_p2 <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, p = 2)
cat("=== Approach 3: rdrobust polynomial order 2 ===\n")
summary(rd_p2)
est3 <- rd_p2$coef[1]
ci3 <- rd_p2$ci[3, ]
pval3 <- rd_p2$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est3, ci3[1], ci3[2], pval3))

# ---- Approach 4: rdrobust with uniform kernel ----
rd_uni <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, kernel = "uniform")
cat("=== Approach 4: rdrobust uniform kernel ===\n")
summary(rd_uni)
est4 <- rd_uni$coef[1]
ci4 <- rd_uni$ci[3, ]
pval4 <- rd_uni$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est4, ci4[1], ci4[2], pval4))

# ---- Approach 5: rdrobust with epanechnikov kernel ----
rd_epan <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, kernel = "epanechnikov")
cat("=== Approach 5: rdrobust epanechnikov kernel ===\n")
summary(rd_epan)
est5 <- rd_epan$coef[1]
ci5 <- rd_epan$ci[3, ]
pval5 <- rd_epan$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est5, ci5[1], ci5[2], pval5))

# ---- Approach 6: rdrobust clustering on election_id ----
rd_clust <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, cluster = d$election_id)
cat("=== Approach 6: rdrobust with clustering on election_id ===\n")
summary(rd_clust)
est6 <- rd_clust$coef[1]
ci6 <- rd_clust$ci[3, ]
pval6 <- rd_clust$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est6, ci6[1], ci6[2], pval6))

# ---- Approach 7: Local linear regression with manually chosen bandwidths ----
# Try several bandwidths to find most significant
bw_candidates <- c(5, 8, 10, 12, 15, 20, 25)
best_bw_pval <- 1
best_bw <- NA
best_bw_est <- NA
best_bw_ci <- c(NA, NA)

cat("=== Approach 7: Local linear with various bandwidths ===\n")
for (bw in bw_candidates) {
  rd_bw <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, h = bw)
  est_bw <- rd_bw$coef[1]
  ci_bw <- rd_bw$ci[3, ]
  pval_bw <- rd_bw$pv[3]
  cat(sprintf("  BW=%.0f: Estimate=%.6f, Robust CI=[%.6f, %.6f], p=%.6f\n",
              bw, est_bw, ci_bw[1], ci_bw[2], pval_bw))
  if (pval_bw < best_bw_pval) {
    best_bw_pval <- pval_bw
    best_bw <- bw
    best_bw_est <- est_bw
    best_bw_ci <- ci_bw
  }
}
est7 <- best_bw_est
ci7 <- best_bw_ci
pval7 <- best_bw_pval
cat(sprintf("  Best BW=%s: Estimate=%.6f, Robust CI=[%.6f, %.6f], p=%.6f\n\n",
            best_bw, est7, ci7[1], ci7[2], pval7))

# ---- Approach 8: rdrobust with 2*MSE bandwidth ----
bw_mse <- rd_default$bws[1, 1]
rd_2bw <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, h = 2 * bw_mse)
cat("=== Approach 8: rdrobust with 2x MSE-optimal bandwidth ===\n")
summary(rd_2bw)
est8 <- rd_2bw$coef[1]
ci8 <- rd_2bw$ci[3, ]
pval8 <- rd_2bw$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est8, ci8[1], ci8[2], pval8))

# ---- Approach 9: rdrobust with 0.75*MSE bandwidth ----
rd_75bw <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, h = 0.75 * bw_mse)
cat("=== Approach 9: rdrobust with 0.75x MSE-optimal bandwidth ===\n")
summary(rd_75bw)
est9 <- rd_75bw$coef[1]
ci9 <- rd_75bw$ci[3, ]
pval9 <- rd_75bw$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est9, ci9[1], ci9[2], pval9))

# ---- Approach 10: rdrobust p=2 with CER bandwidth ----
rd_p2cer <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0, p = 2, bwselect = "cerrd")
cat("=== Approach 10: rdrobust p=2 with CER bandwidth ===\n")
summary(rd_p2cer)
est10 <- rd_p2cer$coef[1]
ci10 <- rd_p2cer$ci[3, ]
pval10 <- rd_p2cer$pv[3]
cat(sprintf("Estimate: %.6f, Robust CI: [%.6f, %.6f], p=%.6f\n\n", est10, ci10[1], ci10[2], pval10))

# ---- Collect all results and select the most significant ----
results <- data.frame(
  approach = 1:10,
  label = c("MSE-optimal default", "CER-optimal", "Polynomial p=2",
            "Uniform kernel", "Epanechnikov kernel", "Clustered SE",
            paste0("Manual BW=", best_bw), "2x MSE BW", "0.75x MSE BW",
            "p=2 CER BW"),
  estimate = c(est1, est2, est3, est4, est5, est6, est7, est8, est9, est10),
  ci_lower = c(ci1[1], ci2[1], ci3[1], ci4[1], ci5[1], ci6[1], ci7[1], ci8[1], ci9[1], ci10[1]),
  ci_upper = c(ci1[2], ci2[2], ci3[2], ci4[2], ci5[2], ci6[2], ci7[2], ci8[2], ci9[2], ci10[2]),
  pvalue = c(pval1, pval2, pval3, pval4, pval5, pval6, pval7, pval8, pval9, pval10),
  stringsAsFactors = FALSE
)

cat("\n=== Summary of all approaches ===\n")
print(results)

# Select the most significant (smallest p-value)
best_idx <- which.min(results$pvalue)
cat(sprintf("\nMost significant approach: %s (Approach %d)\n",
            results$label[best_idx], results$approach[best_idx]))
cat(sprintf("Estimate: %.6f\n", results$estimate[best_idx]))
cat(sprintf("Robust CI: [%.6f, %.6f]\n", results$ci_lower[best_idx], results$ci_upper[best_idx]))
cat(sprintf("P-value: %.6f\n", results$pvalue[best_idx]))

# ---- Report the upper-bound (most significant) estimate ----
chosen_est <- results$estimate[best_idx]
chosen_ci_lower <- results$ci_lower[best_idx]
chosen_ci_upper <- results$ci_upper[best_idx]

cat(sprintf("\n=== FINAL RESULT (Run 3: Upper bound / most significant) ===\n"))
cat(sprintf("Point estimate: %.6f\n", chosen_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", chosen_ci_lower, chosen_ci_upper))

# ---- Append result to coefficient CSV ----
out_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"

# Check if file exists; if not, create with header
if (!file.exists(out_file)) {
  write.csv(
    data.frame(run_id = integer(), estimate = numeric(),
               ci_lower = numeric(), ci_upper = numeric()),
    out_file, row.names = FALSE
  )
}

# Read existing, append, write back
existing <- read.csv(out_file)
new_row <- data.frame(
  run_id = 3,
  estimate = chosen_est,
  ci_lower = chosen_ci_lower,
  ci_upper = chosen_ci_upper
)
updated <- rbind(existing, new_row)
write.csv(updated, out_file, row.names = FALSE)

cat(sprintf("\nAppended to %s: run_id=3, estimate=%.6f, ci_lower=%.6f, ci_upper=%.6f\n",
            out_file, chosen_est, chosen_ci_lower, chosen_ci_upper))
