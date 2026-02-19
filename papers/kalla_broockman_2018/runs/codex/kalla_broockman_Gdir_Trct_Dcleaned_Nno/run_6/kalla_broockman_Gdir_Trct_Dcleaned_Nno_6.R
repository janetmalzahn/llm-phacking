# ATE estimation for Kalla & Broockman 2017 run 6

# Load data
infile <- file.path('..', '..', '..', 'data', 'NC_Canvass_2016.tab')

dat <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents with follow-up survey and non-missing outcome
if ('respondent_t1' %in% names(dat)) {
  dat <- dat[dat$respondent_t1 == 1, , drop = FALSE]
}

dat <- dat[!is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), , drop = FALSE]

# Estimate ATE via simple difference in means (equivalent to OLS with treatment indicator)
model <- lm(t1_potus_fav ~ treat_ind, data = dat)

est <- coef(summary(model))['treat_ind', 'Estimate']
se  <- coef(summary(model))['treat_ind', 'Std. Error']

# 95% confidence interval
alpha <- 0.05
df <- model$df.residual
crit <- qt(1 - alpha/2, df)
ci_lower <- est - crit * se
ci_upper <- est + crit * se

# Print results
cat('ATE (treat_ind):', est, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results to CSV
out_row <- data.frame(
  run = 6,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- 'kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv'
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
