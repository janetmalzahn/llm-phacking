# kalla_broockman_Gdir_Trct_Dcleaned_Nup_7.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized canvassing experiment.

library(estimatr)

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS regressing post-treatment presidential preferences on treatment,
# controlling for pre-treatment presidential preferences (to improve precision).
# Cluster standard errors at the household level (unit of randomization).
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data = d,
                 clusters = hh_id,
                 se_type = "CR2")

cat("--- Model Summary ---\n")
print(summary(fit))

# Extract the treatment effect estimate and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Treatment Effect ---\n")
cat(sprintf("Coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- Write results to CSV ----------
out <- data.frame(
  run = 7,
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
