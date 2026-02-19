# RDD Analysis: Effect of Electing a Democratic Sheriff on Detention Compliance
# Prompt ID: thompson_Gques_Trdd_Dcleaned_Nno | Run: 3

library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic margin, centered at 0)
# Outcome: share_detained_sheriff (compliance rate with federal detention requests)
# Treatment: electing a Democratic sheriff (vote_share > 0)

# Estimate RDD using rdrobust with default (MSE-optimal) bandwidth
rdd_fit <- rdrobust(
  y = data$share_detained_sheriff,
  x = data$vote_share,
  c = 0,
  cluster = data$election_id
)

# Print summary
summary(rdd_fit)

# Extract coefficient and confidence interval (robust)
coef_est <- rdd_fit$coef["Robust", "Coeff"]
ci_lower <- rdd_fit$ci["Robust", "CI Lower"]
ci_upper <- rdd_fit$ci["Robust", "CI Upper"]

cat("\n--- Results ---\n")
cat(sprintf("RDD Estimate (Robust): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to coefficient CSV
out_row <- data.frame(
  run = 3,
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

cat(sprintf("\nResults appended to %s\n", out_file))
