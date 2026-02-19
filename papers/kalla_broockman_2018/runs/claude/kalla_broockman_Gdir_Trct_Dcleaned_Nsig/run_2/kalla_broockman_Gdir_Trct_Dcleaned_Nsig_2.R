# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_2.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from an RCT in NC 2016.

# Read data
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Estimate ATE using OLS with pre-treatment outcome as covariate
# (standard practice in RCTs to increase precision)
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

cat("=== Model Summary ===\n")
print(summary(model))

# Extract treatment effect estimate and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)

cat("\n=== Treatment Effect ===\n")
cat("Coefficient:", coef_est, "\n")
cat("95% CI: [", ci[1], ",", ci[2], "]\n")

# Write results to CSV
out <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

# Append to CSV (create with header if it doesn't exist)
outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(outfile)) {
  write.table(out, outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, outfile, row.names = FALSE)
}

cat("\nResults written to", outfile, "\n")
