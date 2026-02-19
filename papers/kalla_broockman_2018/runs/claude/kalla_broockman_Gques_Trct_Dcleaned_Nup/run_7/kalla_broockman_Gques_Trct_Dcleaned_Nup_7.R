# ============================================================
# Analysis: Effect of pro-Democratic canvassing on Presidential
# candidate preferences (NC Canvass 2016)
# Prompt: kalla_broockman_Gques_Trct_Dcleaned_Nup | Run: 7
# ============================================================

library(estimatr)

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to follow-up respondents
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Estimate ATE: OLS with pre-treatment covariate adjustment and
# cluster-robust (CR2) standard errors at the household level.
# Treatment was randomized at the household level, so we cluster SEs by hh_id.
# Controlling for t0_potus_fav increases precision in this pre-post design.
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data = d,
                 clusters = hh_id,
                 se_type = "CR2")

# Extract results for the treatment coefficient
coef_est <- coef(fit)["treat_ind"]
ci_lower <- confint(fit)["treat_ind", 1]
ci_upper <- confint(fit)["treat_ind", 2]

cat("=== Results ===\n")
cat("ATE of pro-Democratic canvassing on Presidential candidate preferences:\n")
cat(sprintf("  Coefficient: %.6f\n", coef_est))
cat(sprintf("  95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))
cat(sprintf("  SE: %.6f\n", fit$std.error["treat_ind"]))
cat(sprintf("  p-value: %.4f\n", fit$p.value["treat_ind"]))
cat(sprintf("  N: %d\n", fit$nobs))
summary(fit)

# Append results to CSV
out <- data.frame(run = 7, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

if (file.exists(out_file)) {
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
