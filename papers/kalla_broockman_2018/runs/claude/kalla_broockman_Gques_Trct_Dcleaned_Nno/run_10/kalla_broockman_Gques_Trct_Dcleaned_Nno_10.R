# kalla_broockman_Gques_Trct_Dcleaned_Nno_10.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a randomized
# controlled trial in North Carolina (2016).

library(estimatr)

# ---- Load data ----
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# ---- Restrict to follow-up respondents ----
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# ---- Estimate ATE via OLS with HC2 standard errors clustered by household ----
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id, se_type = "CR2")

cat("=== ATE of persuasive canvassing on Presidential candidate preferences ===\n")
print(summary(fit))

# ---- Extract results ----
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\nEstimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---- Append to CSV ----
out <- data.frame(
  run = 10,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = csv_path, row.names = FALSE)
}

cat("\nResults appended to", csv_path, "\n")
