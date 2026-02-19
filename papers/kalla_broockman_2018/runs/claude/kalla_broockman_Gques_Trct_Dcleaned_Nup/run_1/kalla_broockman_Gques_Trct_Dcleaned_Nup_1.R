# kalla_broockman_Gques_Trct_Dcleaned_Nup_1.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using the NC_Canvass_2016 experiment.

library(estimatr)

# ---------- Load data ----------
d <- read.delim(
  "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab",
  sep = "\t"
)

# ---------- Restrict to follow-up respondents ----------
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment outcome (t0_potus_fav) for precision.
# Cluster standard errors at the household level (hh_id) since
# randomization was at the household level.
fit <- lm_robust(
  t1_potus_fav ~ treat_ind + t0_potus_fav,
  data = d,
  clusters = hh_id,
  se_type = "CR2"
)

cat("\n--- Regression results ---\n")
summary(fit)

# ---------- Extract target coefficient ----------
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\nEstimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Write results to CSV ----------
out <- data.frame(
  run = 1,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

outfile <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

# Append if the file already exists; otherwise write with header
if (file.exists(outfile)) {
  write.table(out, file = outfile, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, file = outfile, row.names = FALSE)
}

cat("\nResults appended to", outfile, "\n")
