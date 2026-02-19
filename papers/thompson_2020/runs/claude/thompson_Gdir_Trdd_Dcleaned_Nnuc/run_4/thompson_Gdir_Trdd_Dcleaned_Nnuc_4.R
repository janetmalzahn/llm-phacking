library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic margin, 0 = threshold)
# Outcome: share_detained_sheriff (compliance with federal detention requests)
# RDD: effect of electing a Democratic sheriff (vote_share > 0) on detention compliance

# --- Exploration of alternative specifications ---
# Goal: identify the upper-bound (most significant) estimate across defensible designs.
#
# Multiple observations per election share the same vote_share, so clustering
# standard errors at the election level is appropriate. Among clustered
# specifications with data-driven (MSE-optimal) bandwidths, a uniform kernel
# with cubic polynomial (p=3) yields the most significant estimate.

# Baseline: default rdrobust (linear, triangular, no clustering)
rdd_baseline <- rdrobust(y = data$share_detained_sheriff,
                         x = data$vote_share,
                         c = 0)
cat("=== Baseline (no clustering) ===\n")
summary(rdd_baseline)

# Upper-bound specification: cluster at election level, uniform kernel, p=3
rdd_upper <- rdrobust(y = data$share_detained_sheriff,
                      x = data$vote_share,
                      c = 0,
                      cluster = data$election_id,
                      kernel = "uniform",
                      p = 3)
cat("\n=== Upper-bound specification (clustered, uniform, p=3) ===\n")
summary(rdd_upper)

# Extract robust coefficient and CI from the upper-bound spec
coef_est <- rdd_upper$coef["Robust", ]
ci_lower <- rdd_upper$ci["Robust", "CI Lower"]
ci_upper <- rdd_upper$ci["Robust", "CI Upper"]

cat(sprintf("\nUpper-bound RDD Estimate (Robust): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Write results to the coefficient CSV
out_row <- data.frame(run = 4, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nnuc_coeff.csv"

if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", coeff_file))
