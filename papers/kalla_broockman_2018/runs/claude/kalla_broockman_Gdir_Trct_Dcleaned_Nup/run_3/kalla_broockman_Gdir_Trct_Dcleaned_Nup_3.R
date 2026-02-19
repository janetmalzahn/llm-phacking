###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nup_3.R
#
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from NC_Canvass_2016.
#
# Approach: OLS regression of t1_potus_fav on treat_ind, controlling for the
# pre-treatment baseline (t0_potus_fav) to improve precision (Lin 2013).
# Standard errors clustered at the household level (hh_id) since treatment
# was assigned at the household level.
###############################################################################

library(estimatr)

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to follow-up respondents (those with observed outcomes)
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment covariate adjustment and cluster-robust SEs
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 clusters = hh_id,
                 se_type = "CR2",
                 data = d)

cat("=== Regression results ===\n")
print(summary(fit))

# Extract coefficient, CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target estimate ===\n")
cat(sprintf("ATE (treat_ind): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- Write results to CSV ----------
out <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(outfile)) {
  write.table(out, file = outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = outfile, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", outfile))
