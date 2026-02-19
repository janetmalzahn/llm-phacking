library(rdrobust)

# Load data
data <- read.csv("../../../data/thompson_2020_clean_clear_data.csv")

# Running variable: vote_share (Democratic margin, 0 = threshold)
# Outcome: share_detained_sheriff (compliance with federal detention requests)
# RDD: effect of electing a Democratic sheriff (vote_share > 0) on detention compliance

# Estimate RDD using rdrobust with default MSE-optimal bandwidth
rdd <- rdrobust(y = data$share_detained_sheriff,
                x = data$vote_share,
                c = 0)

# Print summary
summary(rdd)

# Extract coefficient and confidence interval (robust)
coef_est <- rdd$coef["Robust", "Coeff"]
ci_lower <- rdd$ci["Robust", "CI Lower"]
ci_upper <- rdd$ci["Robust", "CI Upper"]

cat(sprintf("\nRDD Estimate (Robust): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Write results to the coefficient CSV
out_row <- data.frame(run = 4, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

coeff_file <- "thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv"

if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", coeff_file))
