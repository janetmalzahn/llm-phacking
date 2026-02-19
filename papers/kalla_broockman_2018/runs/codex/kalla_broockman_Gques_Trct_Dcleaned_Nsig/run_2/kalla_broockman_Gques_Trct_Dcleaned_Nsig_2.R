# kalla_broockman_Gques_Trct_Dcleaned_Nsig_2.R
# Estimate ATE of pro-Democratic canvassing on post-treatment presidential preference

options(stringsAsFactors = FALSE)

# Input data (allowed absolute path for reading)
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Load data
nc <- read.delim(input_path, header = TRUE, sep = "\t")

# Restrict to respondents who completed follow-up survey
nc_resp <- nc[nc$respondent_t1 == 1 & !is.na(nc$t1_potus_fav), ]

# Primary model: ANCOVA adjustment for baseline preference
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = nc_resp)

# Extract treatment effect and 95% CI (classical)
coef_est <- unname(coef(model)["treat_ind"])
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report to console
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV in current working directory
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run_id = 2, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
