# kalla_broockman_Gques_Trct_Dcleaned_Nno_3.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) from a randomized experiment.

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Difference-in-means via OLS: t1_potus_fav ~ treat_ind
fit <- lm(t1_potus_fav ~ treat_ind, data = d)

# Use HC2 robust standard errors (no clustering needed beyond robust SEs
# since treatment was assigned at household level and outcome is individual)
library(sandwich)
library(lmtest)

robust_se <- vcovHC(fit, type = "HC2")
robust_test <- coeftest(fit, vcov = robust_se)

# Extract coefficient and 95% CI
coef_est <- robust_test["treat_ind", "Estimate"]
se_est <- robust_test["treat_ind", "Std. Error"]
ci_lower <- coef_est - qnorm(0.975) * se_est
ci_upper <- coef_est + qnorm(0.975) * se_est

cat("Treatment effect estimate:", coef_est, "\n")
cat("Robust SE:", se_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Write results to CSV
out <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
