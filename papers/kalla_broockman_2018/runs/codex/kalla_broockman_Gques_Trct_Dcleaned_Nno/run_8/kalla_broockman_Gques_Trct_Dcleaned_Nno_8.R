# kalla_broockman_Gques_Trct_Dcleaned_Nno_8.R
# Estimate ATE of persuasive canvassing on post-treatment presidential candidate preference

# Read data
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
df <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep follow-up respondents with non-missing outcome and treatment
analysis_df <- subset(df, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

# Two-sample t-test (Welch) for difference in means
# H1: treatment (treat_ind=1) minus placebo (treat_ind=0)
analysis_df$treat_ind <- as.integer(analysis_df$treat_ind)

# Ensure both groups present
if (length(unique(analysis_df$treat_ind)) != 2) {
  stop("Treatment indicator does not have two groups after filtering.")
}

tt <- t.test(t1_potus_fav ~ treat_ind, data = analysis_df)

# Extract estimate and CI
# t.test returns estimates for group means; difference is mean of group 1 minus group 0
coef_est <- unname(diff(tt$estimate))
ci_low <- unname(tt$conf.int[1])
ci_high <- unname(tt$conf.int[2])

# Print results
cat("ATE (treatment - placebo):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_row <- data.frame(
  run = 8,
  coef = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
