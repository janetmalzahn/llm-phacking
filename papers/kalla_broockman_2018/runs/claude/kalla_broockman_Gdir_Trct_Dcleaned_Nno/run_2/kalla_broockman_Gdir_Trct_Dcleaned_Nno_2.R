# kalla_broockman_Gdir_Trct_Dcleaned_Nno_2.R
# Estimate ATE of pro-Democratic persuasive canvassing on Presidential candidate preferences

library(estimatr)

# Load data
data_path <- file.path(".", "papers", "kalla_broockman_2017", "data",
  "NC_Canvass_2016.tab")
d <- read.delim(data_path)

# Restrict to follow-up survey respondents (those with observed outcome)
d <- d[!is.na(d$t1_potus_fav), ]

# Estimate ATE using OLS with robust (HC2) standard errors, clustered by household
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id, se_type = "CR2")

cat("=== Treatment Effect Estimate ===\n")
summary(fit)

# Extract coefficient and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\nEstimated ATE:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV
out <- data.frame(run = 2, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(outfile)) {
  write.table(out, outfile, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(out, outfile, row.names = FALSE)
}

cat("\nResults written to", outfile, "\n")
