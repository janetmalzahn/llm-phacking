# RDD Analysis: Effect of Electing a Democratic Sheriff on Federal Detention Compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nup | Run: 9

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
df <- read.csv(data_path)

# Running variable: vote_share (Democratic vote margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff wins when vote_share > 0

Y <- df$share_detained_sheriff
X <- df$vote_share

# Multiple observations per election (different fiscal years share the same
# vote margin), so cluster standard errors at the election level.
# Uses local linear regression (p=1) with triangular kernel and MSE-optimal bandwidth.
# Robust bias-corrected CIs (Calonico, Cattaneo, Titiunik 2014).
rdd_fit <- rdrobust(y = Y, x = X, c = 0, cluster = df$election_id)

# Extract results
summary(rdd_fit)

# The conventional estimate
coef_est <- rdd_fit$coef[1]  # Conventional estimate
# Robust bias-corrected CI (preferred for inference)
ci_lower <- rdd_fit$ci[3, 1]  # Robust CI lower
ci_upper <- rdd_fit$ci[3, 2]  # Robust CI upper

cat("\n=== RDD Results ===\n")
cat(sprintf("Coefficient (Conventional): %.6f\n", coef_est))
cat(sprintf("Robust 95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth (h): %.4f\n", rdd_fit$bws[1, 1]))
cat(sprintf("N left: %d, N right: %d\n", rdd_fit$N_h[1], rdd_fit$N_h[2]))

# Append results to coefficient file
out_row <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"
if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", coeff_file))
