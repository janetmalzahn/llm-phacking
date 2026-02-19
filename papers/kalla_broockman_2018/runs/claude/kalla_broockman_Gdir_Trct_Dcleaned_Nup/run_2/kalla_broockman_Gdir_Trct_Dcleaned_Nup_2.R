##############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nup_2.R
#
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using a randomized controlled trial from NC 2016.
#
# Approach:
#   - Restrict to follow-up survey respondents (respondent_t1 == 1)
#   - OLS regression of t1_potus_fav on treat_ind, controlling for
#     pre-treatment outcome (t0_potus_fav) to improve precision
#   - Cluster standard errors at the household level (hh_id), since
#     treatment was randomized at the household level
#   - Report HC2 cluster-robust standard errors
##############################################################################

library(estimatr)

# ---------- Load data ----------
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# ---------- Restrict to follow-up respondents ----------
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]
cat("N (follow-up respondents):", nrow(d), "\n")

# ---------- Estimate ATE with covariate adjustment ----------
# Control for pre-treatment outcome to improve precision.
# Cluster SEs at household level (unit of randomization).
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data = d,
                 clusters = hh_id,
                 se_type = "CR2")

cat("\n--- Regression results ---\n")
print(summary(fit))

# ---------- Extract target coefficient ----------
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Treatment effect estimate ---\n")
cat("Coefficient:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Append results to CSV ----------
result_row <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

# Check if file exists; if so, append without header; if not, create with header
if (file.exists(csv_path)) {
  write.table(result_row, file = csv_path, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = csv_path, row.names = FALSE)
}

cat("\nResults appended to:", csv_path, "\n")
