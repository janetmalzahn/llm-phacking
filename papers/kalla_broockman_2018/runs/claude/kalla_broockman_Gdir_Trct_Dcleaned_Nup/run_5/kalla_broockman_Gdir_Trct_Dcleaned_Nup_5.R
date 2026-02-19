###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nup_5.R
#
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a randomized
# controlled trial (NC_Canvass_2016).
#
# Approach:
#   - Restrict to follow-up survey respondents (respondent_t1 == 1)
#   - OLS regression of t1_potus_fav on treat_ind, controlling for the
#     pre-treatment measure t0_potus_fav (covariate adjustment improves
#     precision; standard in field experiments)
#   - Cluster-robust standard errors at the household level (hh_id),
#     since treatment was assigned at the household level
#   - HC2 cluster-robust variance estimator (via sandwich/lmtest)
###############################################################################

# Load required packages
library(sandwich)
library(lmtest)

# ---------- Read data ----------
data_path <- "../../../data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# ---------- Restrict to follow-up respondents ----------
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# ---------- Fit OLS with pre-treatment covariate ----------
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

# ---------- Cluster-robust standard errors by household ----------
cl_vcov <- vcovCL(fit, cluster = d$hh_id, type = "HC2")
cl_test <- coeftest(fit, vcov = cl_vcov)

# ---------- Extract coefficient and confidence interval ----------
coef_est <- cl_test["treat_ind", "Estimate"]
se_est   <- cl_test["treat_ind", "Std. Error"]
df_res   <- fit$df.residual

# 95% CI using t-distribution
ci_lower <- coef_est - qt(0.975, df_res) * se_est
ci_upper <- coef_est + qt(0.975, df_res) * se_est

# ---------- Report results ----------
cat("=== Estimation Results ===\n")
cat(sprintf("ATE estimate (treat_ind): %.6f\n", coef_est))
cat(sprintf("Cluster-robust SE:        %.6f\n", se_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("t-stat: %.4f, p-value: %.4f\n",
            cl_test["treat_ind", "t value"],
            cl_test["treat_ind", "Pr(>|t|)"]))
cat("\nFull model summary with cluster-robust SEs:\n")
print(cl_test)

# ---------- Append results to CSV ----------
out_row <- data.frame(
  run       = 5,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
needs_header <- !file.exists(csv_file)
write.table(out_row, file = csv_file, append = TRUE, sep = ",",
            row.names = FALSE, col.names = needs_header)

cat(sprintf("\nResults appended to %s\n", csv_file))
