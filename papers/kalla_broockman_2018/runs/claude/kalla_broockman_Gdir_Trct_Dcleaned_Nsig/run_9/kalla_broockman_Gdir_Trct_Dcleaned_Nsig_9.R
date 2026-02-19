# Analysis script for Kalla & Broockman canvassing experiment
# Estimate ATE of persuasive canvassing on Presidential candidate preferences

# Load data
d <- read.delim(
  "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab",
  sep = "\t"
)

# Restrict to follow-up respondents (those with observed outcomes)
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# Estimate ATE using OLS with pre-treatment covariate adjustment
# Controlling for baseline outcome (t0_potus_fav) improves precision
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

# Extract treatment effect estimate and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)

cat("=== Treatment Effect Estimate ===\n")
cat("Coefficient (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci[1], ",", ci[2], "]\n")
cat("Summary:\n")
print(summary(model))

# Write results to CSV
out <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

# Append to results file
outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(outfile)) {
  write.table(out, file = outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = outfile, row.names = FALSE)
}

cat("\nResults written to", outfile, "\n")
