# Analysis for Kalla & Broockman 2017 replication run 2

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents with follow-up and non-missing outcome
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]

# Ensure treatment indicator is numeric
analysis_df$treat_ind <- as.numeric(analysis_df$treat_ind)

# Main model: post-treatment outcome on treatment, controlling for baseline preference
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_df)

est <- coef(model)["treat_ind"]
ci <- confint(model)["treat_ind", ]

# Report target coefficient and CI
cat("Estimated ATE (treat_ind):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_row <- data.frame(run = 2, estimate = est, ci_lower = ci[1], ci_upper = ci[2])

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  updated <- rbind(existing, out_row)
  write.csv(updated, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
