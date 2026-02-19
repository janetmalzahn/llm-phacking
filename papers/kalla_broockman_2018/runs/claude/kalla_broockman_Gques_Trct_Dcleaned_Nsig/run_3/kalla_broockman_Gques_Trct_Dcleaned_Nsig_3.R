# kalla_broockman_Gques_Trct_Dcleaned_Nsig_3.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using OLS with cluster-robust SEs.

# Load data
data_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")
d <- read.delim(data_path)

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# OLS: regress post-treatment outcome on treatment indicator
fit <- lm(t1_potus_fav ~ treat_ind, data = d)

# Cluster-robust standard errors at the household level
# Use sandwich + lmtest if available; otherwise use HC2 robust SEs
if (requireNamespace("sandwich", quietly = TRUE) &&
    requireNamespace("lmtest", quietly = TRUE)) {
  library(sandwich)
  library(lmtest)
  # Cluster-robust variance (CR1)
  cl_vcov <- vcovCL(fit, cluster = d$hh_id)
  cl_test <- coeftest(fit, vcov = cl_vcov)
  est  <- cl_test["treat_ind", "Estimate"]
  se   <- cl_test["treat_ind", "Std. Error"]
} else {
  # Fallback: conventional OLS SEs
  est <- coef(fit)["treat_ind"]
  se  <- summary(fit)$coefficients["treat_ind", "Std. Error"]
}

# 95% confidence interval
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

cat("Estimate:", est, "\n")
cat("SE:", se, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", 2 * pnorm(-abs(est / se)), "\n")

# Append results to CSV
out_csv <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
row_out <- data.frame(run = 3, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)
write.table(row_out, file = out_csv, append = TRUE, sep = ",",
            col.names = !file.exists(out_csv), row.names = FALSE)
