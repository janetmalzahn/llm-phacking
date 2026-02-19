# kalla_broockman_Gques_Trct_Dcleaned_Nsig_6.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized controlled trial.

# ---------- Load data ----------
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path)

# ---------- Restrict to follow-up respondents ----------
# Only subjects who completed the post-treatment survey have an observed outcome.
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# ---------- Estimate ATE ----------
# OLS regression of post-treatment Presidential candidate preferences on the
# treatment indicator, controlling for the pre-treatment measure of the same
# outcome. Adjusting for the baseline measure of the outcome is the standard
# approach in experiments with a pre-treatment covariate: it is unbiased and
# improves precision.
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

cat("=== Regression Results ===\n")
print(summary(model))

# ---------- Extract coefficient and 95% CI ----------
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target Coefficient (treat_ind) ===\n")
cat(sprintf("  Estimate : %.6f\n", coef_est))
cat(sprintf("  95%% CI  : [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- Append results to CSV ----------
out_row <- data.frame(
  run       = 6,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"

# Append without header if file exists, otherwise write with header
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", csv_path))
