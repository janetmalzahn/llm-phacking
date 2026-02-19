# kalla_broockman_Gques_Trct_Dcleaned_Nno_9.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a randomized experiment.

library(estimatr)

# ---- Load data ----
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# ---- Restrict to follow-up respondents ----
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---- Estimate ATE via OLS with HC2 robust SEs ----
# Simple difference-in-means: no blocking or stratification in design
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, se_type = "HC2")
cat("Model summary:\n")
summary(fit)

# ---- Extract coefficient and 95% CI ----
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Results ---\n")
cat("ATE estimate (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---- Append to output CSV ----
out_row <- data.frame(
  run      = 9,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("Results appended to", csv_path, "\n")
