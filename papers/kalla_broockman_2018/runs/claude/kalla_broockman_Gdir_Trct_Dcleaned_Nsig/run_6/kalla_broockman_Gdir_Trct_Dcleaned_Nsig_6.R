# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_6.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from the NC Canvass 2016 RCT.

# ---------- Load data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# ---------- Restrict to follow-up respondents ----------
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# Simple difference-in-means: OLS of post-treatment outcome on treatment,
# controlling for pre-treatment baseline to improve precision.
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)
summary(fit)

# Extract coefficient and 95% CI for treat_ind
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Append results to CSV ----------
out_row <- data.frame(
  run    = 6,
  coeff  = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, append = TRUE, sep = ",",
              col.names = FALSE, row.names = FALSE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}

cat("Results appended to", csv_file, "\n")
