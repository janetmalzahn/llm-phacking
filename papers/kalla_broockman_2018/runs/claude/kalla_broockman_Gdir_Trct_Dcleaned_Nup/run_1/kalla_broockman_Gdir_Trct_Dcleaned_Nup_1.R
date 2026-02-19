# kalla_broockman_Gdir_Trct_Dcleaned_Nup_1.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a randomized
# controlled trial in North Carolina's 2016 general election.

library(estimatr)

# ---------- Load data ----------
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# ---------- Restrict to follow-up respondents ----------
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment outcome (t0_potus_fav) as covariate for precision,
# clustering standard errors at the household level (hh_id) since treatment
# was assigned at the household level.
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data = d,
                 clusters = hh_id,
                 se_type = "CR2")

cat("=== Regression results ===\n")
print(summary(fit))

# ---------- Extract target coefficient ----------
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target coefficient (treat_ind) ===\n")
cat("Estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Write results to CSV ----------
out <- data.frame(
  run = 1,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"

# If file exists, append without header; otherwise write with header
if (file.exists(out_file)) {
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
