# kalla_broockman_Gques_Trct_Dcleaned_Nsig_9.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized controlled trial.

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1, ]

# OLS regression: outcome on treatment, controlling for pre-treatment baseline
# Treatment was randomly assigned (no blocking/stratification), so the
# simple difference-in-means is unbiased. Including the pre-treatment
# outcome as a covariate improves precision.
# Cluster standard errors by household (hh_id) since treatment was
# assigned at the household level.

library(sandwich)
library(lmtest)

model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

# Cluster-robust standard errors by household
cl_vcov <- vcovCL(model, cluster = d$hh_id)
cl_test <- coeftest(model, vcov. = cl_vcov)

# Extract treatment effect estimate and confidence interval
coef_est <- cl_test["treat_ind", "Estimate"]
se_est   <- cl_test["treat_ind", "Std. Error"]
ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est

cat("=== Results ===\n")
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("Cluster-robust SE:", se_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", cl_test["treat_ind", "Pr(>|t|)"], "\n")

# Append results to the shared CSV
out_row <- data.frame(
  run       = 9,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("Results appended to", csv_path, "\n")
