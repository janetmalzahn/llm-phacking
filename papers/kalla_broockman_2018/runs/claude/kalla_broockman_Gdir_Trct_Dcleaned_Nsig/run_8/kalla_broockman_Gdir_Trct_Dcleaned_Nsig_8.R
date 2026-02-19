# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_8.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a simple RCT (no blocking/stratification).

# ---------- Load data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# Restrict to respondents who completed the follow-up survey
d <- d[is.finite(d$respondent_t1), ]

# ---------- Estimate ATE ----------
# OLS with pre-treatment covariate adjustment (Lin 2013 style is standard for
# RCTs; here we use the pre-treatment measure of the outcome to increase
# precision while preserving unbiasedness).
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

cat("=== Model Summary ===\n")
print(summary(model))

# Extract treatment effect estimate and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)

cat("\n=== Treatment Effect ===\n")
cat(sprintf("  Estimate : %.5f\n", coef_est))
cat(sprintf("  95%% CI  : [%.5f, %.5f]\n", ci[1], ci[2]))
cat(sprintf("  p-value  : %.4f\n", summary(model)$coefficients["treat_ind", "Pr(>|t|)"]))

# ---------- Write results ----------
out <- data.frame(
  run = 8,
  estimate = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"

if (file.exists(outfile)) {
  existing <- read.csv(outfile)
  combined <- rbind(existing, out)
  write.csv(combined, outfile, row.names = FALSE)
} else {
  write.csv(out, outfile, row.names = FALSE)
}

cat("\nResults appended to", outfile, "\n")
