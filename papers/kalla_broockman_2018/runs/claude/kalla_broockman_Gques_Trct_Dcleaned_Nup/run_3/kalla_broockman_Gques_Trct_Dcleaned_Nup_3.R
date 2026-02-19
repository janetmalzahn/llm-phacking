# kalla_broockman_Gques_Trct_Dcleaned_Nup_3.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a door-to-door
# canvassing RCT in North Carolina (2016).

library(estimatr)

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# ---------- Restrict to follow-up respondents (observed outcomes) ----------
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment outcome (t0_potus_fav) as covariate for precision.
# Cluster standard errors at the household level (hh_id) since treatment was
# assigned at the household level and some households contain multiple members.
# Use CR2 (HC2-equivalent for clusters) for small-sample correction.
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data    = d,
                 clusters = hh_id,
                 se_type  = "CR2")

cat("\n--- Model Summary ---\n")
print(summary(fit))

# ---------- Extract results ----------
coef_est <- coef(fit)["treat_ind"]
ci       <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Treatment Effect Estimate ---\n")
cat("Coefficient (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Append to output CSV ----------
out_row <- data.frame(run = 3, coef = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, file = out_file, sep = ",", append = TRUE,
              col.names = FALSE, row.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
