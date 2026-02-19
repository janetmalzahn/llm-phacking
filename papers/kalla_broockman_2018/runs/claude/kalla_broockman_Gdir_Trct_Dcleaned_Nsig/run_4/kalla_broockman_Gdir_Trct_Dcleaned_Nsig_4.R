# Analysis script for Kalla & Broockman 2017 replication
# Estimate ATE of persuasive canvassing on Presidential candidate preferences

# Load data
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# Restrict to respondents who completed the follow-up survey
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# OLS regression of post-treatment preference on treatment, controlling for
# pre-treatment preference (improves precision in an RCT)
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

cat("=== Regression Results ===\n")
print(summary(fit))

# Extract treatment effect estimate and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment Effect ===\n")
cat("Coefficient:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", summary(fit)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# Append results to CSV
out <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
