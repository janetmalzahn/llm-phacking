# kalla_broockman_Gques_Trct_Dcleaned_Nsig_8.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized controlled trial.

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# ---------- Restrict to follow-up respondents ----------
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# ---------- Estimate ATE ----------
# OLS regression of post-treatment outcome on treatment indicator,
# controlling for the pre-treatment measure of the outcome to improve
# precision (standard in experimental analysis; see Lin 2013).
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

cat("=== Regression Results ===\n")
print(summary(model))

# ---------- Extract treatment effect ----------
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment Effect Estimate ===\n")
cat("Coefficient (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Write results to CSV ----------
out <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_file)) {
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
