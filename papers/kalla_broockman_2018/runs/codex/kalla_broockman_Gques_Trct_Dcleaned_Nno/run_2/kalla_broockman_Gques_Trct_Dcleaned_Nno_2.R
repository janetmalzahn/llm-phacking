# R script for Kalla Broockman 2018 analysis run 2
# Reads NC_Canvass_2016.tab, estimates ATE of treatment on post-treatment preference.

# Read data (tab-delimited)
dat <- read.delim("../../../data/NC_Canvass_2016.tab", stringsAsFactors = FALSE)

# Restrict to respondents who completed follow-up survey
analysis <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# Difference-in-means via linear regression
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis)

# Extract coefficient and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Print results
cat("ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_row <- data.frame(run = 2, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
