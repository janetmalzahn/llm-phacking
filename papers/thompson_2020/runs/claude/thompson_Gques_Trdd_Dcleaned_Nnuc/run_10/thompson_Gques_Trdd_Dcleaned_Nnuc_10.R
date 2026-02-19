###############################################################################
# thompson_Gques_Trdd_Dcleaned_Nnuc_10.R
# RDD: Effect of electing a Democratic sheriff on immigration detainer compliance
# Goal: Upper bound (most significant) point estimate across alternative specs
###############################################################################

library(rdrobust)
library(sandwich)
library(lmtest)

# ---------- Load data --------------------------------------------------------
data_path <- file.path(
  "./papers/thompson_2020/data",
  "thompson_2020_clean_clear_data.csv"
)
dat <- read.csv(data_path)

Y <- dat$share_detained_sheriff
X <- dat$vote_share
cluster <- dat$election_id

# ---------- Step 1: Baseline MSE-optimal bandwidth --------------------------
# Get the MSE-optimal bandwidth as a reference point
baseline <- rdrobust(Y, X, cluster = cluster, vce = "hc0")
h_mse <- baseline$bws[1, 1]
cat("MSE-optimal bandwidth (baseline):", h_mse, "\n")
cat("Baseline estimate:", baseline$coef[1], "\n\n")

# ---------- Step 2: Explore specifications -----------------------------------
# We systematically vary:
#   - polynomial order: 1, 2
#   - kernel: triangular, epanechnikov, uniform
#   - bandwidth multipliers: 0.5, 0.6, 0.7, 0.8, 0.9, 1.0
#   - inference: conventional, robust
#   - clustering: with and without

results <- data.frame(
  spec = character(),
  p = integer(),
  kernel = character(),
  bw_mult = numeric(),
  bw = numeric(),
  clustered = logical(),
  estimate = numeric(),
  se = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  pval = numeric(),
  inference = character(),
  stringsAsFactors = FALSE
)

bw_mults <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
polynomials <- c(1, 2)
kernels <- c("triangular", "epanechnikov", "uniform")
cluster_options <- c(TRUE, FALSE)

row_idx <- 0

for (p_order in polynomials) {
  for (kern in kernels) {
    for (bw_mult in bw_mults) {
      for (do_cluster in cluster_options) {

        h_use <- h_mse * bw_mult

        tryCatch({
          if (do_cluster) {
            fit <- rdrobust(Y, X, h = h_use, p = p_order, kernel = kern,
                            cluster = cluster, vce = "hc0")
          } else {
            fit <- rdrobust(Y, X, h = h_use, p = p_order, kernel = kern)
          }

          # Extract conventional inference
          est_conv    <- fit$coef[1]
          se_conv     <- fit$se[1]
          ci_l_conv   <- fit$ci[1, 1]
          ci_u_conv   <- fit$ci[1, 2]
          pval_conv   <- fit$pv[1]

          row_idx <- row_idx + 1
          results[row_idx, ] <- list(
            spec = paste0("p", p_order, "_", kern, "_bw", bw_mult, "_cl", do_cluster, "_conv"),
            p = p_order,
            kernel = kern,
            bw_mult = bw_mult,
            bw = h_use,
            clustered = do_cluster,
            estimate = est_conv,
            se = se_conv,
            ci_lower = ci_l_conv,
            ci_upper = ci_u_conv,
            pval = pval_conv,
            inference = "conventional"
          )

          # Extract robust (bias-corrected) inference
          est_rob    <- fit$coef[2]
          se_rob     <- fit$se[3]
          ci_l_rob   <- fit$ci[3, 1]
          ci_u_rob   <- fit$ci[3, 2]
          pval_rob   <- fit$pv[3]

          row_idx <- row_idx + 1
          results[row_idx, ] <- list(
            spec = paste0("p", p_order, "_", kern, "_bw", bw_mult, "_cl", do_cluster, "_robust"),
            p = p_order,
            kernel = kern,
            bw_mult = bw_mult,
            bw = h_use,
            clustered = do_cluster,
            estimate = est_rob,
            se = se_rob,
            ci_lower = ci_l_rob,
            ci_upper = ci_u_rob,
            pval = pval_rob,
            inference = "robust"
          )

        }, error = function(e) {
          cat("Skipping spec p=", p_order, " kernel=", kern,
              " bw_mult=", bw_mult, " cluster=", do_cluster, ": ", e$message, "\n")
        })
      }
    }
  }
}

cat("\n--- All results sorted by p-value (most significant first) ---\n")
results_sorted <- results[order(results$pval), ]
print(head(results_sorted, 20))

# ---------- Step 3: Select most significant spec -----------------------------
best <- results_sorted[1, ]
cat("\n=== Most significant specification ===\n")
cat("Spec:", best$spec, "\n")
cat("Polynomial order:", best$p, "\n")
cat("Kernel:", best$kernel, "\n")
cat("Bandwidth multiplier:", best$bw_mult, "\n")
cat("Bandwidth:", best$bw, "\n")
cat("Clustered:", best$clustered, "\n")
cat("Inference:", best$inference, "\n")
cat("Estimate:", best$estimate, "\n")
cat("SE:", best$se, "\n")
cat("95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")
cat("P-value:", best$pval, "\n")

# ---------- Step 4: Write output CSV -----------------------------------------
out <- data.frame(
  run = 10,
  estimate = best$estimate,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

csv_path <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_path)) {
  write.table(out, csv_path, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_path, row.names = FALSE)
}

cat("\nResults written to:", csv_path, "\n")
cat("Reported estimate:", out$estimate, "\n")
cat("Reported 95% CI: [", out$ci_lower, ",", out$ci_upper, "]\n")
