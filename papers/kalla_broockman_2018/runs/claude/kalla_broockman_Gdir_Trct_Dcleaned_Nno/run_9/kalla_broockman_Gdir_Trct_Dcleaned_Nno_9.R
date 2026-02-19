# kalla_broockman_Gdir_Trct_Dcleaned_Nno_9.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized controlled trial.

# Read data
d <- read.delim(file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
))

# Restrict to respondents who completed the follow-up survey
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# OLS regression: outcome ~ treatment
fit <- lm(t1_potus_fav ~ treat_ind, data = d)

# Extract coefficient, standard error, and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)

cat("ATE estimate:", coef_est, "\n")
cat("95% CI: [", ci[1], ",", ci[2], "]\n")

# Append result to CSV
out <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}
