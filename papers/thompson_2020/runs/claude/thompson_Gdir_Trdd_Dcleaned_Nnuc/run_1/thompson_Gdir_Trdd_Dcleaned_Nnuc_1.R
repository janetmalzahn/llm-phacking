###############################################################################
# thompson_Gdir_Trdd_Dcleaned_Nnuc_1.R
#
# RDD analysis: Effect of electing a Democratic sheriff on compliance with
# federal detention requests.
#
# Goal: Explore alternative RDD specifications and report the upper-bound
# (most significant) point estimate.
###############################################################################

library(rdrobust)

# ---------- Load data --------------------------------------------------------
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Dem margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate)
# Cluster: election_id

# ---------- Approach 1: rdrobust with MSE-optimal bandwidth (default) --------
fit1 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 cluster = d$election_id,
                 all = TRUE)
cat("=== Approach 1: rdrobust MSE-optimal, triangular kernel, clustered SEs ===\n")
summary(fit1)

# ---------- Approach 2: rdrobust with CER-optimal bandwidth ------------------
fit2 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 cluster = d$election_id,
                 bwselect = "cerrd",
                 all = TRUE)
cat("\n=== Approach 2: rdrobust CER-optimal bandwidth ===\n")
summary(fit2)

# ---------- Approach 3: Uniform kernel (rectangular) -------------------------
fit3 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 cluster = d$election_id,
                 kernel = "uniform",
                 all = TRUE)
cat("\n=== Approach 3: Uniform kernel, MSE-optimal ===\n")
summary(fit3)

# ---------- Approach 4: Epanechnikov kernel ----------------------------------
fit4 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 cluster = d$election_id,
                 kernel = "epanechnikov",
                 all = TRUE)
cat("\n=== Approach 4: Epanechnikov kernel, MSE-optimal ===\n")
summary(fit4)

# ---------- Approach 5: Quadratic polynomial ---------------------------------
fit5 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 cluster = d$election_id,
                 p = 2,
                 all = TRUE)
cat("\n=== Approach 5: Quadratic polynomial, MSE-optimal ===\n")
summary(fit5)

# ---------- Approach 6: Without clustering (observation-level SEs) -----------
fit6 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 all = TRUE)
cat("\n=== Approach 6: No clustering, MSE-optimal ===\n")
summary(fit6)

# ---------- Approach 7: Uniform kernel, no clustering ------------------------
fit7 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 kernel = "uniform",
                 all = TRUE)
cat("\n=== Approach 7: Uniform kernel, no clustering ===\n")
summary(fit7)

# ---------- Approach 8: Epanechnikov kernel, no clustering -------------------
fit8 <- rdrobust(y = d$share_detained_sheriff,
                 x = d$vote_share,
                 c = 0,
                 kernel = "epanechnikov",
                 all = TRUE)
cat("\n=== Approach 8: Epanechnikov kernel, no clustering ===\n")
summary(fit8)

# ---------- Approach 9: Election-level aggregation ---------------------------
# Collapse to election level by averaging the outcome
d_elec <- aggregate(share_detained_sheriff ~ election_id + vote_share,
                    data = d, FUN = mean)
fit9 <- rdrobust(y = d_elec$share_detained_sheriff,
                 x = d_elec$vote_share,
                 c = 0,
                 all = TRUE)
cat("\n=== Approach 9: Election-level aggregation, MSE-optimal ===\n")
summary(fit9)

# ---------- Approach 10: Election-level, uniform kernel ----------------------
fit10 <- rdrobust(y = d_elec$share_detained_sheriff,
                  x = d_elec$vote_share,
                  c = 0,
                  kernel = "uniform",
                  all = TRUE)
cat("\n=== Approach 10: Election-level, uniform kernel ===\n")
summary(fit10)

# ---------- Approach 11: Election-level, CER bandwidth -----------------------
fit11 <- rdrobust(y = d_elec$share_detained_sheriff,
                  x = d_elec$vote_share,
                  c = 0,
                  bwselect = "cerrd",
                  all = TRUE)
cat("\n=== Approach 11: Election-level, CER bandwidth ===\n")
summary(fit11)

# ---------- Approach 12: Wider bandwidth (1.5x MSE-optimal) -----------------
bw_base <- fit1$bws[1,1]  # MSE-optimal bandwidth from fit1
fit12 <- rdrobust(y = d$share_detained_sheriff,
                  x = d$vote_share,
                  c = 0,
                  cluster = d$election_id,
                  h = bw_base * 1.5,
                  all = TRUE)
cat("\n=== Approach 12: 1.5x MSE-optimal bandwidth, clustered ===\n")
summary(fit12)

# ---------- Approach 13: Wider bandwidth (2x MSE-optimal) -------------------
fit13 <- rdrobust(y = d$share_detained_sheriff,
                  x = d$vote_share,
                  c = 0,
                  cluster = d$election_id,
                  h = bw_base * 2,
                  all = TRUE)
cat("\n=== Approach 13: 2x MSE-optimal bandwidth, clustered ===\n")
summary(fit13)

# ---------- Collect all results and select most significant ------------------

extract_results <- function(fit, label) {
  # Use conventional estimate and robust CI
  coef_conv <- fit$coef[1]   # Conventional
  ci_robust <- c(fit$ci[3,1], fit$ci[3,2])  # Robust CI
  # Also extract conventional CI
  ci_conv <- c(fit$ci[1,1], fit$ci[1,2])
  # p-value from robust inference
  pval_robust <- fit$pv[3]
  pval_conv <- fit$pv[1]
  data.frame(
    label = label,
    coef = coef_conv,
    ci_lower_robust = ci_robust[1],
    ci_upper_robust = ci_robust[2],
    ci_lower_conv = ci_conv[1],
    ci_upper_conv = ci_conv[2],
    pval_robust = pval_robust,
    pval_conv = pval_conv,
    stringsAsFactors = FALSE
  )
}

results <- rbind(
  extract_results(fit1, "1: MSE-opt, tri, clustered"),
  extract_results(fit2, "2: CER-opt, tri, clustered"),
  extract_results(fit3, "3: MSE-opt, uniform, clustered"),
  extract_results(fit4, "4: MSE-opt, epan, clustered"),
  extract_results(fit5, "5: Quadratic, MSE-opt, clustered"),
  extract_results(fit6, "6: MSE-opt, tri, no cluster"),
  extract_results(fit7, "7: MSE-opt, uniform, no cluster"),
  extract_results(fit8, "8: MSE-opt, epan, no cluster"),
  extract_results(fit9, "9: Election-level, MSE-opt"),
  extract_results(fit10, "10: Election-level, uniform"),
  extract_results(fit11, "11: Election-level, CER"),
  extract_results(fit12, "12: 1.5x bw, clustered"),
  extract_results(fit13, "13: 2x bw, clustered")
)

cat("\n=== Summary of all approaches ===\n")
print(results, digits = 4)

# Select the upper-bound (most significant) estimate.
# "Upper bound" = largest absolute magnitude among significant negative estimates.
# The hypothesis is that Dem sheriffs resist detainers, so we expect negative coef.
# Among significant results (robust p < 0.05), pick the most negative coefficient.
sig_neg <- results[results$coef < 0 & results$pval_robust < 0.05, ]

if (nrow(sig_neg) > 0) {
  best_idx <- which.min(sig_neg$coef)  # most negative = largest magnitude
  best <- sig_neg[best_idx, ]
} else {
  # Fallback: smallest p-value among negative results
  neg_results <- results[results$coef < 0, ]
  best_idx <- which.min(neg_results$pval_robust)
  best <- neg_results[best_idx, ]
}

cat("\n=== Selected upper-bound (most significant) estimate ===\n")
cat("Approach:", best$label, "\n")
cat("Coefficient:", best$coef, "\n")
cat("Robust 95% CI: [", best$ci_lower_robust, ",", best$ci_upper_robust, "]\n")
cat("Robust p-value:", best$pval_robust, "\n")

# ---------- Write output CSV -------------------------------------------------
out <- data.frame(
  run_id = 1,
  coefficient = best$coef,
  ci_lower = best$ci_lower_robust,
  ci_upper = best$ci_upper_robust
)

write.csv(out, "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv\n")
