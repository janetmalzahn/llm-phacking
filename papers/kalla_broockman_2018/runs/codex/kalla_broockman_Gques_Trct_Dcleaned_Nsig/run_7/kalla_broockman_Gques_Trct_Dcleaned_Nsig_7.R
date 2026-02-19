# Clean, transparent analysis for Run 7
# Prompt: kalla_broockman_Gques_Trct_Dcleaned_Nsig | Run: 7

# Read data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
dat <- read.table(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Analysis sample: respondents who completed follow-up and have observed outcome
analysis <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# Estimate ATE via difference in means (OLS with treatment only)
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis)

coef_est <- unname(coef(fit)["treat_ind"])
ci <- confint(fit)["treat_ind", ]
ci_lower <- unname(ci[1])
ci_upper <- unname(ci[2])

# Report to console
cat("ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_row <- data.frame(run = 7, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
