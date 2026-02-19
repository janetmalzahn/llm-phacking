# kalla_broockman_Gdir_Trct_Dcleaned_Nup_6.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from an RCT in NC 2016.

library(estimatr)

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to follow-up respondents (those with observed outcomes)
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment outcome (t0_potus_fav) as covariate for precision,
# HC2 robust standard errors clustered at the household level.
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data      = d,
                 clusters  = hh_id,
                 se_type   = "CR2")

cat("=== Regression results ===\n")
summary(fit)

# Extract treatment effect estimate and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci       <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment effect (treat_ind) ===\n")
cat(sprintf("  Estimate : %.6f\n", coef_est))
cat(sprintf("  95%% CI  : [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- Append results to CSV ----------
out_row <- data.frame(
  run      = 6,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
