## thompson_Gdir_Trdd_Dcleaned_Nsig_3.R
## Regression Discontinuity Design: Effect of electing a Democratic sheriff
## on compliance with federal detention requests.

library(rdrobust)

# ── 1. Load data ──────────────────────────────────────────────────────────────
data_path <- file.path(
  "./papers/thompson_2020/data",
  "thompson_2020_clean_clear_data.csv"
)
df <- read.csv(data_path)

# Running variable: vote_share (centered at 0)
# Outcome: share_detained_sheriff
# Treatment: Democratic sheriff wins when vote_share > 0

# ── 2. RDD estimation using rdrobust ─────────────────────────────────────────
# Use rdrobust with default MSE-optimal bandwidth selection and
# cluster-robust standard errors at the election level.
rdd_fit <- rdrobust(
  y    = df$share_detained_sheriff,
  x    = df$vote_share,
  c    = 0,
  cluster = df$election_id
)

# Print full summary
summary(rdd_fit)

# ── 3. Extract results ───────────────────────────────────────────────────────
# The robust bias-corrected estimate and CI (recommended by Calonico et al.)
coef_est <- rdd_fit$coef["Bias-Corrected", ]
ci_lower <- rdd_fit$ci["Robust", "CI Lower"]
ci_upper <- rdd_fit$ci["Robust", "CI Upper"]

cat("\n=== RDD Results ===\n")
cat(sprintf("Coefficient (bias-corrected): %.6f\n", coef_est))
cat(sprintf("95%% Robust CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth (h): %.4f\n", rdd_fit$bws[1, 1]))
cat(sprintf("N left: %d, N right: %d\n", rdd_fit$N_h[1], rdd_fit$N_h[2]))

# ── 4. Append results to coefficient CSV ─────────────────────────────────────
out_row <- data.frame(
  run      = 3,
  coef     = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"

if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", coeff_file))
