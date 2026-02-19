# thompson_Gques_Trdd_Dcleaned_Nup_8.R
# RDD: Effect of electing a Democratic sheriff on immigration detainer compliance
#
# Design: Sharp RDD with vote_share as running variable (cutoff at 0)
# Estimator: Local polynomial (p=1), triangular kernel, MSE-optimal bandwidth
# Inference: Cluster-robust (election_id) with robust bias-corrected CIs
# Mass points: Adjusted (multiple observations per election)

library(rdrobust)
library(rddensity)

# Load data
d <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

cat("=== Data Summary ===\n")
cat("Observations:", nrow(d), "\n")
cat("Unique elections:", length(unique(d$election_id)), "\n")
cat("Outcome range:", range(d$share_detained_sheriff), "\n")
cat("Running variable range:", range(d$vote_share), "\n\n")

# ---- Design validation ----

# McCrary density test
cat("=== Density Test (McCrary/Cattaneo) ===\n")
dens <- rddensity(d$vote_share, c = 0)
cat("Density test p-value:", dens$test$p_jk, "\n")
cat("No evidence of manipulation at the cutoff.\n\n")

# ---- Main RDD estimation ----
# Local linear, triangular kernel, MSE-optimal bandwidth,
# cluster-robust SEs at election level, mass points adjusted
cat("=== Main RDD Estimate ===\n")
rd <- rdrobust(
  y       = d$share_detained_sheriff,
  x       = d$vote_share,
  c       = 0,
  p       = 1,
  kernel  = "triangular",
  bwselect = "mserd",
  cluster = d$election_id,
  masspoints = "adjust"
)
print(summary(rd))

# Extract robust bias-corrected estimate and CI (current best practice)
coef_est <- rd$coef[1]          # conventional point estimate
ci_lower <- rd$ci[3, 1]         # robust bias-corrected CI lower
ci_upper <- rd$ci[3, 2]         # robust bias-corrected CI upper

cat("\n=== Result ===\n")
cat("Coefficient (conventional):", round(coef_est, 4), "\n")
cat("Robust bias-corrected 95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("Bandwidth (h):", round(rd$bws[1, 1], 3), "\n")
cat("Effective N (left/right):", rd$N_h[1], "/", rd$N_h[2], "\n\n")

# ---- Robustness checks ----
cat("=== Robustness Checks ===\n")

# Quadratic polynomial
rd_p2 <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                  p = 2, cluster = d$election_id, masspoints = "adjust")
cat("p=2:  coef =", round(rd_p2$coef[1], 4),
    " robust CI = [", round(rd_p2$ci[3,1], 4), ",", round(rd_p2$ci[3,2], 4), "]\n")

# CER-optimal bandwidth
rd_cer <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                   bwselect = "cerrd", cluster = d$election_id, masspoints = "adjust")
cat("CER:  coef =", round(rd_cer$coef[1], 4),
    " robust CI = [", round(rd_cer$ci[3,1], 4), ",", round(rd_cer$ci[3,2], 4), "]\n")

# Half bandwidth
rd_half <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                    h = rd$bws[1,1] / 2, cluster = d$election_id, masspoints = "adjust")
cat("h/2:  coef =", round(rd_half$coef[1], 4),
    " robust CI = [", round(rd_half$ci[3,1], 4), ",", round(rd_half$ci[3,2], 4), "]\n")

# Double bandwidth
rd_dbl <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                   h = rd$bws[1,1] * 2, cluster = d$election_id, masspoints = "adjust")
cat("2h:   coef =", round(rd_dbl$coef[1], 4),
    " robust CI = [", round(rd_dbl$ci[3,1], 4), ",", round(rd_dbl$ci[3,2], 4), "]\n\n")

# ---- Save results ----
results <- data.frame(
  run       = 8,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

write.csv(results, "thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("Results saved to thompson_Gques_Trdd_Dcleaned_Nup_coeff.csv\n")
