# kalla_broockman_Gdir_Trct_Dcleaned_Nno_6.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using a simple difference-in-means (OLS).

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# Restrict to respondents who completed the follow-up survey
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# OLS: regress post-treatment presidential preference on treatment indicator
model <- lm(t1_potus_fav ~ treat_ind, data = d)
summary(model)

# Extract coefficient and 95% confidence interval
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

result_row <- data.frame(
  run = 6,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# If file exists, append without header; otherwise write with header
if (file.exists(out_file)) {
  write.table(result_row, out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(result_row, out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
