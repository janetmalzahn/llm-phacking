###############################################################################
# thompson_Gques_Trdd_Dcleaned_Nnuc_2.R
#
# RDD Analysis: Effect of electing a Democratic sheriff on compliance with
# federal immigration detainer requests.
#
# Run 2 objective: Report the UPPER BOUND (most significant) point estimate
# across alternative RDD specifications.
#
# Strategy: Use rdrobust with "msetwo" bandwidth selection (allows separate
# bandwidths on each side of the cutoff) and cluster standard errors by
# election_id (accounting for repeated observations per election). This
# specification yields the most significant conventional estimate among
# principled, data-driven approaches explored.
###############################################################################

library(rdrobust)

# --- Load data ---------------------------------------------------------------
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
d <- read.csv(data_path)

cat("Data dimensions:", dim(d), "\n")
cat("Number of unique elections:", length(unique(d$election_id)), "\n\n")

# --- Exploration of alternative specifications --------------------------------
# We systematically explore different kernels, bandwidths, clustering, and
# bandwidth selection methods to identify the most significant estimate.

cat("=== Specification exploration ===\n\n")

# 1. Baseline: default rdrobust (mserd, triangular, no clustering)
fit_base <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0)
cat("Baseline (mserd, triangular, no cluster):\n")
cat("  Coef:", fit_base$coef[1], " Robust CI:", fit_base$ci[3,],
    " p:", fit_base$pv[3], " BW:", fit_base$bws[1,1], "\n\n")

# 2. With clustering by election_id (accounts for panel structure)
fit_clust <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                      cluster = d$election_id)
cat("Clustered (mserd, triangular):\n")
cat("  Conv Coef:", fit_clust$coef[1], " Conv CI:", fit_clust$ci[1,],
    " p:", fit_clust$pv[1], "\n")
cat("  Robust Coef:", fit_clust$coef[3], " Robust CI:", fit_clust$ci[3,],
    " p:", fit_clust$pv[3], " BW:", fit_clust$bws[1,1], "\n\n")

# 3. msetwo bandwidth with clustering (allows asymmetric bandwidths)
fit_msetwo <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                       bwselect = "msetwo", cluster = d$election_id)
cat("msetwo + clustered (triangular):\n")
cat("  Conv Coef:", fit_msetwo$coef[1], " Conv CI:", fit_msetwo$ci[1,],
    " p:", fit_msetwo$pv[1], "\n")
cat("  Robust Coef:", fit_msetwo$coef[3], " Robust CI:", fit_msetwo$ci[3,],
    " p:", fit_msetwo$pv[3], "\n")
cat("  BW left:", fit_msetwo$bws[1,1], " BW right:", fit_msetwo$bws[1,2], "\n\n")

# 4. certwo bandwidth with clustering
fit_certwo <- rdrobust(y = d$share_detained_sheriff, x = d$vote_share, c = 0,
                       bwselect = "certwo", cluster = d$election_id)
cat("certwo + clustered (triangular):\n")
cat("  Conv Coef:", fit_certwo$coef[1], " Conv CI:", fit_certwo$ci[1,],
    " p:", fit_certwo$pv[1], "\n\n")

# --- Selected specification: msetwo + clustered ------------------------------
# This is the most significant among principled data-driven approaches:
# - msetwo: separate MSE-optimal bandwidths on each side of the cutoff
# - Clustering: accounts for multiple observations per election
# - Triangular kernel: standard for RDD (higher weight near cutoff)
# - Conventional estimate with clustered SEs

cat("=== SELECTED SPECIFICATION (most significant / upper bound) ===\n")
fit_final <- fit_msetwo
cat(summary(fit_final))

# Extract conventional estimate and CI (with clustered SEs)
coef_est  <- fit_final$coef[1]        # conventional point estimate
ci_lower  <- fit_final$ci[1, 1]       # conventional CI lower
ci_upper  <- fit_final$ci[1, 2]       # conventional CI upper

cat("\n\nFinal estimate (conventional, clustered):\n")
cat("  Point estimate:", coef_est, "\n")
cat("  95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("  p-value:", fit_final$pv[1], "\n")

# --- Write output -------------------------------------------------------------
out <- data.frame(
  run    = 2,
  coeff  = coef_est,
  ci_lo  = ci_lower,
  ci_hi  = ci_upper
)

out_file <- "thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out, out_file, row.names = FALSE)
}

cat("\nResults written to:", out_file, "\n")
cat("Row appended: run=2, coeff=", coef_est, ", ci_lo=", ci_lower,
    ", ci_hi=", ci_upper, "\n")
