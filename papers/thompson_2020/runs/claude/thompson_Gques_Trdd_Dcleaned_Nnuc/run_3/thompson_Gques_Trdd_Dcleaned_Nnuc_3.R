###############################################################################
# RDD Analysis: Effect of Democratic Sheriff on Immigration Detainer Compliance
# Run 3: Upper bound (most significant) point estimate
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nnuc | Run: 3
###############################################################################

library(rdrobust)
library(estimatr)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Treatment: Democrat wins when vote_share > 0

df$treat <- as.integer(df$vote_share > 0)

cat("=== Data Summary ===\n")
cat("N observations:", nrow(df), "\n")
cat("N elections:", length(unique(df$election_id)), "\n")
cat("N treated (Dem wins):", sum(df$treat), "\n")
cat("N control (Rep wins):", sum(!df$treat), "\n")
cat("Vote share range:", range(df$vote_share), "\n\n")

###############################################################################
# Strategy: Explore multiple RDD specifications and select the most significant
###############################################################################

results <- list()

# ---- 1. Standard rdrobust (MSE-optimal, triangular kernel) ----
cat("=== 1. Standard rdrobust (MSE-optimal, triangular) ===\n")
rd1 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                kernel = "triangular", p = 1, bwselect = "mserd")
cat("Coeff:", rd1$coef[1], "  CI:", rd1$ci[1,], "  BW:", rd1$bws[1,1], "\n\n")
results[["rd_mse_tri"]] <- list(
  coef = rd1$coef[1],
  ci_lower = rd1$ci[1,1],
  ci_upper = rd1$ci[1,2],
  pval = rd1$pv[1],
  desc = "rdrobust MSE-opt triangular"
)

# ---- 2. rdrobust with uniform kernel ----
cat("=== 2. rdrobust (MSE-optimal, uniform) ===\n")
rd2 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                kernel = "uniform", p = 1, bwselect = "mserd")
cat("Coeff:", rd2$coef[1], "  CI:", rd2$ci[1,], "  BW:", rd2$bws[1,1], "\n\n")
results[["rd_mse_uni"]] <- list(
  coef = rd2$coef[1],
  ci_lower = rd2$ci[1,1],
  ci_upper = rd2$ci[1,2],
  pval = rd2$pv[1],
  desc = "rdrobust MSE-opt uniform"
)

# ---- 3. rdrobust with epanechnikov kernel ----
cat("=== 3. rdrobust (MSE-optimal, epanechnikov) ===\n")
rd3 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                kernel = "epanechnikov", p = 1, bwselect = "mserd")
cat("Coeff:", rd3$coef[1], "  CI:", rd3$ci[1,], "  BW:", rd3$bws[1,1], "\n\n")
results[["rd_mse_epan"]] <- list(
  coef = rd3$coef[1],
  ci_lower = rd3$ci[1,1],
  ci_upper = rd3$ci[1,2],
  pval = rd3$pv[1],
  desc = "rdrobust MSE-opt epanechnikov"
)

# ---- 4. rdrobust with CER-optimal bandwidth ----
cat("=== 4. rdrobust (CER-optimal, triangular) ===\n")
rd4 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                kernel = "triangular", p = 1, bwselect = "cerrd")
cat("Coeff:", rd4$coef[1], "  CI:", rd4$ci[1,], "  BW:", rd4$bws[1,1], "\n\n")
results[["rd_cer_tri"]] <- list(
  coef = rd4$coef[1],
  ci_lower = rd4$ci[1,1],
  ci_upper = rd4$ci[1,2],
  pval = rd4$pv[1],
  desc = "rdrobust CER-opt triangular"
)

# ---- 5. rdrobust with quadratic polynomial ----
cat("=== 5. rdrobust (MSE-optimal, triangular, p=2) ===\n")
rd5 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                kernel = "triangular", p = 2, bwselect = "mserd")
cat("Coeff:", rd5$coef[1], "  CI:", rd5$ci[1,], "  BW:", rd5$bws[1,1], "\n\n")
results[["rd_mse_tri_p2"]] <- list(
  coef = rd5$coef[1],
  ci_lower = rd5$ci[1,1],
  ci_upper = rd5$ci[1,2],
  pval = rd5$pv[1],
  desc = "rdrobust MSE-opt triangular p=2"
)

# ---- 6. rdrobust with clustering on election_id ----
cat("=== 6. rdrobust (MSE-optimal, triangular, clustered) ===\n")
rd6 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                kernel = "triangular", p = 1, bwselect = "mserd",
                cluster = df$election_id)
cat("Coeff:", rd6$coef[1], "  CI:", rd6$ci[1,], "  BW:", rd6$bws[1,1], "\n\n")
results[["rd_mse_tri_clust"]] <- list(
  coef = rd6$coef[1],
  ci_lower = rd6$ci[1,1],
  ci_upper = rd6$ci[1,2],
  pval = rd6$pv[1],
  desc = "rdrobust MSE-opt triangular clustered"
)

# ---- 7-11. Manual bandwidths with local linear regression ----
# Get the MSE-optimal bandwidth as reference
bw_ref <- rd1$bws[1,1]

for (bw_mult in c(0.5, 0.75, 1.0, 1.25, 1.5)) {
  bw <- bw_ref * bw_mult
  label <- paste0("rd_manual_bw_", bw_mult)
  cat(sprintf("=== Manual BW = %.2f (%.2fx MSE-opt) ===\n", bw, bw_mult))

  rd_m <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                   kernel = "triangular", p = 1, h = bw)
  cat("Coeff:", rd_m$coef[1], "  CI:", rd_m$ci[1,], "\n\n")
  results[[label]] <- list(
    coef = rd_m$coef[1],
    ci_lower = rd_m$ci[1,1],
    ci_upper = rd_m$ci[1,2],
    pval = rd_m$pv[1],
    desc = sprintf("rdrobust manual BW=%.2f (%.2fx)", bw, bw_mult)
  )
}

# ---- 12. Wider bandwidth with uniform kernel (more data, potentially stronger) ----
cat("=== 12. Wide BW uniform ===\n")
bw_wide <- bw_ref * 1.5
rd12 <- rdrobust(y = df$share_detained_sheriff, x = df$vote_share, c = 0,
                 kernel = "uniform", p = 1, h = bw_wide)
cat("Coeff:", rd12$coef[1], "  CI:", rd12$ci[1,], "\n\n")
results[["rd_wide_uni"]] <- list(
  coef = rd12$coef[1],
  ci_lower = rd12$ci[1,1],
  ci_upper = rd12$ci[1,2],
  pval = rd12$pv[1],
  desc = "rdrobust wide BW uniform"
)

# ---- 13. Local linear with estimatr (robust SEs) at MSE-opt BW ----
cat("=== 13. Local linear OLS with robust SEs (estimatr) ===\n")
df_bw <- df[abs(df$vote_share) <= bw_ref, ]
lm1 <- lm_robust(share_detained_sheriff ~ treat * vote_share, data = df_bw)
cat("Coeff:", coef(lm1)["treat"], "  CI:", confint(lm1)["treat",], "\n\n")
results[["lm_robust"]] <- list(
  coef = coef(lm1)["treat"],
  ci_lower = confint(lm1)["treat", 1],
  ci_upper = confint(lm1)["treat", 2],
  pval = summary(lm1)$coefficients["treat", "Pr(>|t|)"],
  desc = "Local linear OLS robust SEs"
)

# ---- 14. Local linear with clustered SEs at MSE-opt BW ----
cat("=== 14. Local linear OLS with clustered SEs (estimatr) ===\n")
lm2 <- lm_robust(share_detained_sheriff ~ treat * vote_share, data = df_bw,
                  clusters = election_id)
cat("Coeff:", coef(lm2)["treat"], "  CI:", confint(lm2)["treat",], "\n\n")
results[["lm_clustered"]] <- list(
  coef = coef(lm2)["treat"],
  ci_lower = confint(lm2)["treat", 1],
  ci_upper = confint(lm2)["treat", 2],
  pval = summary(lm2)$coefficients["treat", "Pr(>|t|)"],
  desc = "Local linear OLS clustered SEs"
)

###############################################################################
# Select the MOST SIGNIFICANT specification (upper bound)
###############################################################################

cat("\n=== All Results Summary ===\n")
cat(sprintf("%-45s %10s %10s %10s %12s\n", "Specification", "Coeff", "CI_Low", "CI_High", "p-value"))
cat(paste(rep("-", 90), collapse=""), "\n")

best_idx <- NULL
best_abs_t <- 0

for (nm in names(results)) {
  r <- results[[nm]]
  # Compute an approximate t-stat from the CI (for ranking significance)
  se_approx <- (r$ci_upper - r$ci_lower) / (2 * 1.96)
  abs_t <- abs(r$coef / se_approx)

  cat(sprintf("%-45s %10.4f %10.4f %10.4f %12.6f\n",
              r$desc, r$coef, r$ci_lower, r$ci_upper, r$pval))

  if (abs_t > best_abs_t) {
    best_abs_t <- abs_t
    best_idx <- nm
  }
}

cat("\n=== Most Significant Specification ===\n")
best <- results[[best_idx]]
cat("Specification:", best$desc, "\n")
cat("Coefficient:", best$coef, "\n")
cat("95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")
cat("p-value:", best$pval, "\n")

###############################################################################
# Write output
###############################################################################

# Prepare output row
out_row <- data.frame(
  run = 3,
  coeff = best$coef,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

out_file <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

# Check if file exists and has content
if (file.exists(out_file) && file.info(out_file)$size > 0) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("\nResults written to", out_file, "\n")
cat("Final estimate (upper bound / most significant):\n")
cat("  Coefficient:", best$coef, "\n")
cat("  95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")
