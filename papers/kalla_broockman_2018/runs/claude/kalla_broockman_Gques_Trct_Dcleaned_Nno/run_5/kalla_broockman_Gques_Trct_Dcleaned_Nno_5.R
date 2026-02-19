# kalla_broockman_Gques_Trct_Dcleaned_Nno_5.R
# Estimate the ATE of pro-Democratic persuasive canvassing on
# Presidential candidate preferences (t1_potus_fav)

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to respondents who completed follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Fit OLS: outcome ~ treatment, with cluster-robust SEs at household level
fit <- lm(t1_potus_fav ~ treat_ind, data = d)

# Cluster-robust standard errors (HC1) at the household level
# Using sandwich + lmtest packages
library(sandwich)
library(lmtest)

cl_vcov <- vcovCL(fit, cluster = d$hh_id, type = "HC1")
cl_test <- coeftest(fit, vcov = cl_vcov)

# Extract treatment coefficient and 95% CI
coef_est <- cl_test["treat_ind", "Estimate"]
se_est   <- cl_test["treat_ind", "Std. Error"]
ci_lower <- coef_est - qnorm(0.975) * se_est
ci_upper <- coef_est + qnorm(0.975) * se_est

cat("Treatment effect estimate:", coef_est, "\n")
cat("Cluster-robust SE:", se_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Write results to CSV
out <- data.frame(
  run       = 5,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

outfile <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(outfile)) {
  write.table(out, file = outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = outfile, row.names = FALSE)
}

cat("Results appended to", outfile, "\n")
