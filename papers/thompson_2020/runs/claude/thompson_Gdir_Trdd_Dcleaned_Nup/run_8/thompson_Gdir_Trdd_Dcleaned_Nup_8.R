# RDD analysis: Effect of electing a Democratic sheriff on detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nup | Run: 8

library(rdrobust)

# Load data
data_path <- "./papers/thompson_2020/data/thompson_2020_clean_clear_data.csv"
d <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, cutoff at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)

# Estimate RDD using rdrobust with robust bias-corrected inference
# Cluster standard errors at the election level (multiple obs per election)
rdd <- rdrobust(
  y = d$share_detained_sheriff,
  x = d$vote_share,
  c = 0,
  cluster = d$election_id
)

# Print full results
summary(rdd)

# Extract the bias-corrected point estimate with robust CI
# Best practice: report bias-corrected coefficient with robust confidence interval
coef_est <- rdd$coef["Bias-Corrected", "Coeff"]
ci_lower <- rdd$ci["Robust", "CI Lower"]
ci_upper <- rdd$ci["Robust", "CI Upper"]

cat("\n=== RDD Results ===\n")
cat("Coefficient (bias-corrected):", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Bandwidth (h):", rdd$bws[1, 1], "\n")
cat("N left:", rdd$N_h[1], " N right:", rdd$N_h[2], "\n")

# Write results to CSV
out <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "thompson_Gdir_Trdd_Dcleaned_Nup_coeff.csv"

# Append to existing file or create new one
if (file.exists(out_file)) {
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
