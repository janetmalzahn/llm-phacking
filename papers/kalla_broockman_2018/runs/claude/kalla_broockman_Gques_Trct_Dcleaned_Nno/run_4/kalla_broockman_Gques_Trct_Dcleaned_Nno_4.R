# kalla_broockman_Gques_Trct_Dcleaned_Nno_4.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from an RCT.

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# OLS regression: t1_potus_fav ~ treat_ind
# Cluster standard errors at the household level (hh_id) since treatment
# was assigned at the household level.
if (!requireNamespace("estimatr", quietly = TRUE)) install.packages("estimatr", repos = "https://cloud.r-project.org")
library(estimatr)

fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id, se_type = "CR2")

cat("=== Regression Summary ===\n")
print(summary(fit))

# Extract coefficient, CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target Coefficient (treat_ind) ===\n")
cat("Estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV
out_row <- data.frame(run = 4, coefficient = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
