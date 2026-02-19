# RDD Analysis: Effect of Electing a Democratic Sheriff on Detention Compliance
# Prompt: thompson_Gques_Trdd_Dcleaned_Nno | Run: 2

library(rdrobust)

# Load data
data_path <- file.path("..", "..", "..", "data", "thompson_2020_clean_clear_data.csv")
df <- read.csv(data_path)

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: Democratic sheriff elected when vote_share > 0

# Run RDD using rdrobust with default MSE-optimal bandwidth
rd_result <- rdrobust(
  y = df$share_detained_sheriff,
  x = df$vote_share,
  c = 0,
  cluster = df$election_id
)

# Print summary
summary(rd_result)

# Extract conventional estimate and robust confidence interval
coef_est <- rd_result$coef["Conventional", ]
ci_lower <- rd_result$ci["Robust", "CI Lower"]
ci_upper <- rd_result$ci["Robust", "CI Upper"]

cat("\n--- Results ---\n")
cat("RD Estimate (Conventional):", coef_est, "\n")
cat("95% Robust CI: [", ci_lower, ",", ci_upper, "]\n")

# Write results to CSV
out_row <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "thompson_Gques_Trdd_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
