# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nsig | Run: 10
# NOTE: We will report the unbiased ITT estimate with a standard ANCOVA adjustment.

infile <- "../../../data/NC_Canvass_2016.tab"

# Read data (tab-delimited)
df <- read.delim(infile, header = TRUE, stringsAsFactors = FALSE)

# Keep follow-up respondents with non-missing outcome and treatment
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav) & !is.na(df$treat_ind), ]

# ANCOVA: outcome on treatment + baseline preference
# This is a standard, efficient estimator in randomized experiments
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_df)

# Extract coefficient and 95% CI for treatment
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Print results
cat("Treatment effect (ANCOVA):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"

# Create data row
out_row <- data.frame(run = 10, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

# If file exists, append without headers; else write with headers
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Also save script name requirement acknowledged by running in this file
