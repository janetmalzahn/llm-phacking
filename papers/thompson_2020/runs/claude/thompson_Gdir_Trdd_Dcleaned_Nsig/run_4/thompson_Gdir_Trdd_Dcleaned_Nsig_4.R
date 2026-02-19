# RDD Analysis: Effect of electing a Democratic sheriff on federal detention compliance
# Prompt ID: thompson_Gdir_Trdd_Dcleaned_Nsig | Run: 4

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff wins when vote_share > 0

# Run RDD using rdrobust with default optimal bandwidth selection
rd_fit <- rdrobust(
  y = data$share_detained_sheriff,
  x = data$vote_share,
  c = 0,
  cluster = data$election_id,
  all = TRUE
)

summary(rd_fit)

# Extract conventional estimate and confidence interval
coef_est <- rd_fit$coef["Conventional", ]
ci_lower <- rd_fit$ci["Conventional", "CI Lower"]
ci_upper <- rd_fit$ci["Conventional", "CI Upper"]

cat("\n=== Results ===\n")
cat(sprintf("RD Estimate (Conventional): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("Bandwidth: %.4f\n", rd_fit$bws[1, 1]))

# Write results to coefficient CSV
result_row <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv"

if (file.exists(coeff_file)) {
  write.table(result_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = coeff_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", coeff_file))
