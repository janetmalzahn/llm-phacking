# kalla_broockman_Gques_Trct_Dcleaned_Nno_8.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a randomized trial.

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
df <- read.delim(data_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Restrict to respondents who completed the follow-up survey and have
# non-missing outcome
df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]

# Estimate ATE via OLS: regress outcome on treatment indicator
model <- lm(t1_potus_fav ~ treat_ind, data = df)

# Extract coefficient and 95% confidence interval
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("ATE estimate (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# Append results to CSV
out_row <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, file = out_file, append = TRUE, sep = ",",
              col.names = FALSE, row.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("Results appended to", out_file, "\n")
