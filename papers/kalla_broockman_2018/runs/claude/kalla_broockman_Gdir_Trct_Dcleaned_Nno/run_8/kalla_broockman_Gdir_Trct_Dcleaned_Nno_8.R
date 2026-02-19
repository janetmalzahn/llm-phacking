# kalla_broockman_Gdir_Trct_Dcleaned_Nno_8.R
# Estimate ATE of pro-Democratic canvassing on Presidential candidate preferences

library(estimatr)

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# Restrict to follow-up respondents with non-missing outcome
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# OLS regression of outcome on treatment, with HC2 robust SEs clustered by household
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id, se_type = "CR2")

cat("=== Regression Results ===\n")
summary(fit)

# Extract coefficient, CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\nEstimated ATE:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append to CSV
out_row <- data.frame(run = 8, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
