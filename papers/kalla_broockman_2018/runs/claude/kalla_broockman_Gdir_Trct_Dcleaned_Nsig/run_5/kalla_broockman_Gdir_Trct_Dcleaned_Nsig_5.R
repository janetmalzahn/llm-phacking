# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_5.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized controlled trial.

# ---------- Load data ----------
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# ---------- Restrict to follow-up respondents ----------
df <- d[!is.na(d$t1_potus_fav), ]
cat("Analysis sample N:", nrow(df), "\n")

# ---------- Estimate ATE via OLS with pre-treatment covariate ----------
# Controlling for the pre-treatment measure of the outcome (t0_potus_fav)
# is the standard approach in RCT analysis: it increases precision without
# introducing bias because treatment was randomly assigned.
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = df)
cat("\nOLS Results:\n")
print(summary(model))

# ---------- Extract coefficient and 95% CI ----------
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Results ---\n")
cat("Treatment effect estimate:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Append results to CSV ----------
result_row <- data.frame(
  run = 5,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, result_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(result_row, out_file, row.names = FALSE)
}
cat("Results appended to", out_file, "\n")
