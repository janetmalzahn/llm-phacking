# kalla_broockman_Gques_Trct_Dcleaned_Nsig_5.R
# Estimate the ATE of pro-Democratic persuasive canvassing on
# Presidential candidate preferences (t1_potus_fav)

# ---------- Load data ----------
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path)

# ---------- Restrict to follow-up respondents ----------
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE via OLS ----------
# Simple difference-in-means: regress outcome on treatment indicator
fit <- lm(t1_potus_fav ~ treat_ind, data = d)

# ---------- Extract results ----------
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("=== Results ===\n")
cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
print(summary(fit))

# ---------- Append results to CSV ----------
out_row <- data.frame(
  run = 5,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"

if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("Results appended to", csv_path, "\n")
