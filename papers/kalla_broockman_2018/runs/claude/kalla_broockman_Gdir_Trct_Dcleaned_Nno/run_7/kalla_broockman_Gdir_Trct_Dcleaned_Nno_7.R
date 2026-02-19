# kalla_broockman_Gdir_Trct_Dcleaned_Nno_7.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from an RCT in NC 2016.

library(estimatr)

# Read the data
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Estimate ATE using difference-in-means with HC2 robust SEs clustered by household
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id, se_type = "CR2")

cat("=== Model Summary ===\n")
summary(fit)

# Extract the treatment coefficient and 95% CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Results ===\n")
cat("ATE estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to the CSV
out_row <- data.frame(
  run = 7,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("Results appended to", csv_file, "\n")
