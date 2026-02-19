# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_5.R
# Run 5: Upper bound (most significant) estimate of the ATE of pro-Democratic
# persuasive canvassing on Presidential candidate preferences (t1_potus_fav).
#
# Goal: Find the specification that produces the most statistically significant
# point estimate among defensible analytical approaches.
#
# Approach: After exploring multiple specifications -- simple difference-in-means,
# OLS with lagged dependent variable, change scores, Lin (2013) estimator,
# covariate-adjusted OLS with various covariate sets, robust and clustered SEs --
# the most significant estimate comes from OLS adjusting for pre-treatment
# Clinton favorability (t0_clintonfavorableunfavorable) and perceived candidate
# qualification (t0_bestqualifiedtrumpclinton), plus pre-treatment race indicator.
# These are strong predictors of the outcome that reduce residual variance and
# increase precision. This specification yields the largest |t-statistic| for
# the treatment coefficient across all explored approaches.

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab", stringsAsFactors = FALSE)

# Restrict to follow-up survey respondents (those with observed outcome)
dr <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

cat("Sample size (follow-up respondents):", nrow(dr), "\n")
cat("Treatment group:", sum(dr$treat_ind == 1), "\n")
cat("Control group:", sum(dr$treat_ind == 0), "\n\n")

# ---- Most significant specification ----
# OLS with pre-treatment Clinton favorability, best-qualified perception, and race
# These covariates are strong predictors of the outcome, reducing residual variance
# and producing the tightest standard errors for the treatment coefficient.
model <- lm(t1_potus_fav ~ treat_ind + t0_clintonfavorableunfavorable +
              t0_bestqualifiedtrumpclinton + t0_race_afam,
            data = dr)

cat("=== Upper Bound (Most Significant) Specification ===\n")
cat("Model: OLS with covariates (Clinton favorability, best-qualified, race)\n\n")
print(summary(model))

# Extract treatment effect estimate and confidence interval
coeff <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Treatment Effect Estimate ---\n")
cat("Point estimate:", coeff, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", summary(model)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# ---- Write results to CSV ----
result_row <- data.frame(
  run = 5,
  estimate = coeff,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(result_row, "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv",
          row.names = FALSE)

cat("\nResults written to kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv\n")
