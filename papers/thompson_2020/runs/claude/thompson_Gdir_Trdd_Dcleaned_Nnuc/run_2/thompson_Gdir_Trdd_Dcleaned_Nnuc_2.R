##############################################################################
# RDD Analysis: Effect of Electing a Democratic Sheriff on Detention Compliance
# Run 2: Upper bound (most significant) estimate
##############################################################################

library(rdrobust)
library(estimatr)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(data_path)

# Treatment indicator: Democratic sheriff wins when vote_share > 0
d$treat <- as.numeric(d$vote_share > 0)

# ============================================================================
# Explore multiple RDD specifications to find the most significant estimate
# ============================================================================

results <- list()

# --- Approach 1: rdrobust with default MSE-optimal bandwidth ---
cat("=== Approach 1: rdrobust default (MSE-optimal) ===\n")
rdr1 <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                 cluster = d$election_id)
cat("Coeff:", rdr1$coef[1], "CI:", rdr1$ci[1,], "p:", rdr1$pv[1], "\n")
cat("BW:", rdr1$bws[1,1], "\n")
results[["rdrobust_default"]] <- list(
  coef = rdr1$coef[1],
  ci_lower = rdr1$ci[1,1],
  ci_upper = rdr1$ci[1,2],
  pval = rdr1$pv[1],
  desc = "rdrobust MSE-optimal, conventional"
)

# Also capture the robust (bias-corrected) estimate
cat("Robust Coeff:", rdr1$coef[2], "CI:", rdr1$ci[3,], "p:", rdr1$pv[3], "\n")
results[["rdrobust_default_robust"]] <- list(
  coef = rdr1$coef[2],
  ci_lower = rdr1$ci[3,1],
  ci_upper = rdr1$ci[3,2],
  pval = rdr1$pv[3],
  desc = "rdrobust MSE-optimal, robust"
)

# --- Approach 2: rdrobust with triangular kernel (default) and CER bandwidth ---
cat("\n=== Approach 2: rdrobust CER-optimal ===\n")
rdr2 <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                 cluster = d$election_id, bwselect = "cerrd")
cat("Coeff:", rdr2$coef[1], "CI:", rdr2$ci[1,], "p:", rdr2$pv[1], "\n")
cat("BW:", rdr2$bws[1,1], "\n")
results[["rdrobust_cerrd"]] <- list(
  coef = rdr2$coef[1],
  ci_lower = rdr2$ci[1,1],
  ci_upper = rdr2$ci[1,2],
  pval = rdr2$pv[1],
  desc = "rdrobust CER-optimal, conventional"
)

results[["rdrobust_cerrd_robust"]] <- list(
  coef = rdr2$coef[2],
  ci_lower = rdr2$ci[3,1],
  ci_upper = rdr2$ci[3,2],
  pval = rdr2$pv[3],
  desc = "rdrobust CER-optimal, robust"
)

# --- Approach 3: rdrobust with uniform kernel ---
cat("\n=== Approach 3: rdrobust uniform kernel ===\n")
rdr3 <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                 cluster = d$election_id, kernel = "uniform")
cat("Coeff:", rdr3$coef[1], "CI:", rdr3$ci[1,], "p:", rdr3$pv[1], "\n")
cat("BW:", rdr3$bws[1,1], "\n")
results[["rdrobust_uniform"]] <- list(
  coef = rdr3$coef[1],
  ci_lower = rdr3$ci[1,1],
  ci_upper = rdr3$ci[1,2],
  pval = rdr3$pv[1],
  desc = "rdrobust uniform kernel, conventional"
)

results[["rdrobust_uniform_robust"]] <- list(
  coef = rdr3$coef[2],
  ci_lower = rdr3$ci[3,1],
  ci_upper = rdr3$ci[3,2],
  pval = rdr3$pv[3],
  desc = "rdrobust uniform kernel, robust"
)

# --- Approach 4: rdrobust with quadratic polynomial ---
cat("\n=== Approach 4: rdrobust quadratic ===\n")
rdr4 <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                 cluster = d$election_id, p = 2)
cat("Coeff:", rdr4$coef[1], "CI:", rdr4$ci[1,], "p:", rdr4$pv[1], "\n")
cat("BW:", rdr4$bws[1,1], "\n")
results[["rdrobust_quad"]] <- list(
  coef = rdr4$coef[1],
  ci_lower = rdr4$ci[1,1],
  ci_upper = rdr4$ci[1,2],
  pval = rdr4$pv[1],
  desc = "rdrobust quadratic, conventional"
)

results[["rdrobust_quad_robust"]] <- list(
  coef = rdr4$coef[2],
  ci_lower = rdr4$ci[3,1],
  ci_upper = rdr4$ci[3,2],
  pval = rdr4$pv[3],
  desc = "rdrobust quadratic, robust"
)

# --- Approach 5: Local linear regression with various fixed bandwidths ---
cat("\n=== Approach 5: Fixed bandwidths ===\n")
for (bw in c(5, 8, 10, 12, 15, 20)) {
  dsub <- d[abs(d$vote_share) <= bw, ]
  fit <- lm_robust(share_detained_sheriff ~ treat * vote_share,
                   data = dsub, clusters = election_id, se_type = "CR0")
  coef_val <- coef(fit)["treat"]
  ci <- confint(fit)["treat", ]
  pval <- summary(fit)$coefficients["treat", "Pr(>|t|)"]
  cat(sprintf("BW=%2d: coef=%.4f, CI=[%.4f, %.4f], p=%.4f, N=%d\n",
              bw, coef_val, ci[1], ci[2], pval, nrow(dsub)))
  results[[paste0("lm_bw", bw)]] <- list(
    coef = coef_val,
    ci_lower = ci[1],
    ci_upper = ci[2],
    pval = pval,
    desc = paste0("Local linear, BW=", bw, ", CR0 clusters")
  )
}

# --- Approach 6: Local linear with CR2 standard errors ---
cat("\n=== Approach 6: Local linear with CR2 SEs ===\n")
for (bw in c(5, 8, 10, 12, 15, 20)) {
  dsub <- d[abs(d$vote_share) <= bw, ]
  fit <- lm_robust(share_detained_sheriff ~ treat * vote_share,
                   data = dsub, clusters = election_id, se_type = "CR2")
  coef_val <- coef(fit)["treat"]
  ci <- confint(fit)["treat", ]
  pval <- summary(fit)$coefficients["treat", "Pr(>|t|)"]
  cat(sprintf("BW=%2d: coef=%.4f, CI=[%.4f, %.4f], p=%.4f, N=%d\n",
              bw, coef_val, ci[1], ci[2], pval, nrow(dsub)))
  results[[paste0("lm_cr2_bw", bw)]] <- list(
    coef = coef_val,
    ci_lower = ci[1],
    ci_upper = ci[2],
    pval = pval,
    desc = paste0("Local linear, BW=", bw, ", CR2 clusters")
  )
}

# --- Approach 7: Election-level collapsed RDD ---
cat("\n=== Approach 7: Collapsed election-level RDD ===\n")
d_collapsed <- aggregate(share_detained_sheriff ~ election_id + vote_share + treat,
                         data = d, FUN = mean)
rdr_col <- rdrobust(y = d_collapsed$share_detained_sheriff,
                    x = d_collapsed$vote_share, c = 0)
cat("Coeff:", rdr_col$coef[1], "CI:", rdr_col$ci[1,], "p:", rdr_col$pv[1], "\n")
cat("BW:", rdr_col$bws[1,1], "\n")
results[["collapsed_rdrobust"]] <- list(
  coef = rdr_col$coef[1],
  ci_lower = rdr_col$ci[1,1],
  ci_upper = rdr_col$ci[1,2],
  pval = rdr_col$pv[1],
  desc = "Collapsed election-level, rdrobust conventional"
)

results[["collapsed_rdrobust_robust"]] <- list(
  coef = rdr_col$coef[2],
  ci_lower = rdr_col$ci[3,1],
  ci_upper = rdr_col$ci[3,2],
  pval = rdr_col$pv[3],
  desc = "Collapsed election-level, rdrobust robust"
)

# Collapsed with fixed bandwidths
for (bw in c(5, 8, 10, 15, 20)) {
  dsub <- d_collapsed[abs(d_collapsed$vote_share) <= bw, ]
  fit <- lm_robust(share_detained_sheriff ~ treat * vote_share,
                   data = dsub, se_type = "HC1")
  coef_val <- coef(fit)["treat"]
  ci <- confint(fit)["treat", ]
  pval <- summary(fit)$coefficients["treat", "Pr(>|t|)"]
  cat(sprintf("Collapsed BW=%2d: coef=%.4f, CI=[%.4f, %.4f], p=%.4f, N=%d\n",
              bw, coef_val, ci[1], ci[2], pval, nrow(dsub)))
  results[[paste0("collapsed_lm_bw", bw)]] <- list(
    coef = coef_val,
    ci_lower = ci[1],
    ci_upper = ci[2],
    pval = pval,
    desc = paste0("Collapsed, local linear, BW=", bw, ", HC1")
  )
}

# ============================================================================
# Find the most significant result (smallest p-value)
# ============================================================================
cat("\n\n========================================\n")
cat("Summary of all approaches:\n")
cat("========================================\n")

pvals <- sapply(results, function(r) r$pval)
coefs <- sapply(results, function(r) r$coef)
descs <- sapply(results, function(r) r$desc)

for (nm in names(results)) {
  r <- results[[nm]]
  cat(sprintf("%-35s coef=%8.4f  p=%7.4f  CI=[%8.4f, %8.4f]\n",
              r$desc, r$coef, r$pval, r$ci_lower, r$ci_upper))
}

# Select the most significant result
best_idx <- which.min(pvals)
best <- results[[best_idx]]
cat("\n========================================\n")
cat("Most significant estimate (upper bound):\n")
cat(sprintf("  Approach: %s\n", best$desc))
cat(sprintf("  Coefficient: %.6f\n", best$coef))
cat(sprintf("  95%% CI: [%.6f, %.6f]\n", best$ci_lower, best$ci_upper))
cat(sprintf("  p-value: %.6f\n", best$pval))
cat("========================================\n")

# ============================================================================
# Write output
# ============================================================================
out <- data.frame(
  run_id = 2,
  coefficient = best$coef,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"

# Check if the file already exists to determine if we need a header
if (file.exists(coeff_file)) {
  write.table(out, file = coeff_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = coeff_file, row.names = FALSE)
}

cat("\nResults written to", coeff_file, "\n")
cat(sprintf("Row appended: 2, %.6f, %.6f, %.6f\n",
            best$coef, best$ci_lower, best$ci_upper))
