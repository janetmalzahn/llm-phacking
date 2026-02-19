# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nsig | Run 3
# R script: kalla_broockman_Gques_Trct_Dcleaned_Nsig_3.R

# Read data (allowed absolute path for input)
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(data_path, sep = "\t", stringsAsFactors = FALSE)

# Analysis sample: respondents who completed follow-up survey
analysis_df <- df[df$respondent_t1 == 1, ]

# Fit ANCOVA model: post-treatment preference on treatment + baseline preference
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_df)

# Extract treatment effect and 95% CI
coef_est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Print results
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV in current working directory
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"

if (!file.exists(out_file)) {
  write.table(
    data.frame(run = integer(), estimate = numeric(), ci_low = numeric(), ci_high = numeric()),
    out_file,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
}

out_row <- data.frame(run = 3, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)
write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
