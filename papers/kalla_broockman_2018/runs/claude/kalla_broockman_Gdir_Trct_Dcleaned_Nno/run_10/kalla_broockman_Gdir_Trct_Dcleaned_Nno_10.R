# kalla_broockman_Gdir_Trct_Dcleaned_Nno_10.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential candidate preferences

library(estimatr)

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# Restrict to follow-up respondents (those with non-missing outcome)
d <- d[!is.na(d$t1_potus_fav), ]

# OLS regression of outcome on treatment, clustering SEs by household
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id)

# Extract coefficient and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("Estimated ATE:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV
out <- data.frame(run = 10, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}
