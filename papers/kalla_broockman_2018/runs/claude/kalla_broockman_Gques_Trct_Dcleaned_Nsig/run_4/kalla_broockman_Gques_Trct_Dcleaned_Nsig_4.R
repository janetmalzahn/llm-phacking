# kalla_broockman_Gques_Trct_Dcleaned_Nsig_4.R
# Estimate the ATE of pro-Democratic persuasive canvassing on
# Presidential candidate preferences (t1_potus_fav)

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Estimate ATE using OLS, controlling for pre-treatment outcome to improve precision
# This is standard for RCTs: covariate adjustment with the baseline measure of the outcome
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

# Extract treatment effect estimate and 95% confidence interval
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("Treatment effect estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Summary:\n")
print(summary(model))

# Append results to CSV
results <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  write.table(results, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(results, file = out_file, row.names = FALSE)
}
