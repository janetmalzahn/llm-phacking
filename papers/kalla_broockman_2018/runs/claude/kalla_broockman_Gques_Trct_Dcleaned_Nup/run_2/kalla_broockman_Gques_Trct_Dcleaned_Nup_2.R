# kalla_broockman_Gques_Trct_Dcleaned_Nup_2.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using the NC Canvass 2016 RCT data.

library(estimatr)

# ---------- Load data ----------
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path)

# ---------- Restrict to follow-up respondents ----------
d <- d[d$respondent_t1 == 1, ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment outcome covariate for precision;
# cluster SEs at household level (unit of randomization).
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data    = d,
                 clusters = hh_id,
                 se_type  = "CR2")

cat("--- Regression results ---\n")
summary(fit)

# ---------- Extract target coefficient ----------
coef_est <- coef(fit)["treat_ind"]
ci_lower <- confint(fit)["treat_ind", 1]
ci_upper <- confint(fit)["treat_ind", 2]

cat("\n--- Target coefficient (treat_ind) ---\n")
cat(sprintf("Estimate : %.6f\n", coef_est))
cat(sprintf("95%% CI   : [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- Append result to CSV ----------
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

result_row <- data.frame(
  run        = 2,
  estimate   = coef_est,
  ci_lower   = ci_lower,
  ci_upper   = ci_upper
)

# Append without header if file exists, otherwise write with header
if (file.exists(out_file)) {
  write.table(result_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(result_row, file = out_file, row.names = FALSE)
}

cat(sprintf("\nResult appended to %s\n", out_file))
