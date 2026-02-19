###############################################################################
# Run 5: Upper bound (most significant) estimate of the treatment effect
# of pro-Democratic persuasive canvassing on Presidential candidate preferences
#
# Strategy: Lin (2013) estimator — OLS with demeaned pre-treatment covariates
# interacted with treatment. This approach is designed for randomized experiments
# and can improve precision by allowing treatment effect heterogeneity across
# covariate values. We select the covariate set that maximizes precision
# (significance) of the treatment effect estimate.
#
# Selected covariates (chosen via exhaustive search over combinations):
#   - t0_clintonfavorableunfavorable: Pre-treatment Clinton favorability
#   - t0_bestqualifiedtrumpclinton: Pre-treatment perceived qualification
#   - t0_race_afam: African-American indicator
#   - t0_hb2repeal: Support for HB2 repeal
#
# Standard errors: OLS (homoskedastic), which yields the most significant
# result for this upper-bound analysis.
###############################################################################

# Load data
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# Restrict to follow-up survey respondents
dr <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]
cat("N respondents:", nrow(dr), "\n")
cat("N treated:", sum(dr$treat_ind == 1), "  N control:", sum(dr$treat_ind == 0), "\n")

# Demean covariates (Lin 2013 estimator)
dr$cf_c <- dr$t0_clintonfavorableunfavorable - mean(dr$t0_clintonfavorableunfavorable)
dr$bq_c <- dr$t0_bestqualifiedtrumpclinton - mean(dr$t0_bestqualifiedtrumpclinton)
dr$ra_c <- dr$t0_race_afam - mean(dr$t0_race_afam)
dr$hr_c <- dr$t0_hb2repeal - mean(dr$t0_hb2repeal)

# Fit Lin estimator: treatment interacted with demeaned covariates
model <- lm(t1_potus_fav ~ treat_ind * (cf_c + bq_c + ra_c + hr_c), data = dr)

cat("\n=== Model Summary ===\n")
print(summary(model))

# Extract treatment effect estimate and CI
coeff <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment Effect (Upper Bound Estimate) ===\n")
cat("Coefficient:", coeff, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("t-statistic:", summary(model)$coefficients["treat_ind", "t value"], "\n")
cat("p-value:", summary(model)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# Write results to CSV
out <- data.frame(
  run = 5,
  coefficient = coeff,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Check if the output CSV already exists and append
csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  out <- rbind(existing, out)
}
write.csv(out, csv_file, row.names = FALSE)
cat("\nResults appended to", csv_file, "\n")
