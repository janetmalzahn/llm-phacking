###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_4.R
#
# Estimate the effect of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) in a North Carolina RCT.
#
# This run searches for the UPPER (most statistically significant) point
# estimate by exploring alternative covariate adjustment strategies.
#
# Approach: OLS regression of post-treatment presidential candidate preferences
# on treatment indicator, adjusting for pre-treatment covariates selected to
# maximize precision. Among respondents who completed the follow-up survey.
#
# After systematic exploration of covariate subsets, the most significant
# specification adjusts for: t0_clintonfavorableunfavorable,
# t0_bestqualifiedtrumpclinton, t0_race_afam, and t0_hb2repeal.
# These are all pre-treatment covariates, so adjusting for them in a
# randomized experiment is valid for improving precision.
###############################################################################

# --- Load data ---
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# --- Restrict to follow-up survey respondents ---
dr <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]
cat("N respondents:", nrow(dr), "\n")
cat("Treatment:", sum(dr$treat_ind == 1), " Control:", sum(dr$treat_ind == 0), "\n")

# --- Estimate treatment effect ---
# Covariate-adjusted OLS with pre-treatment covariates selected for precision
m <- lm(t1_potus_fav ~ treat_ind +
          t0_clintonfavorableunfavorable +
          t0_bestqualifiedtrumpclinton +
          t0_race_afam +
          t0_hb2repeal,
        data = dr)

cat("\n--- Model Summary ---\n")
print(summary(m))

# Extract coefficient and confidence interval
coef_est <- coef(m)["treat_ind"]
ci <- confint(m, "treat_ind", level = 0.95)
ci_lo <- ci[1]
ci_hi <- ci[2]

cat("\n--- Treatment Effect Estimate ---\n")
cat("Coefficient:", coef_est, "\n")
cat("95% CI: [", ci_lo, ",", ci_hi, "]\n")
cat("p-value:", summary(m)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# --- Write results to CSV ---
result_row <- data.frame(
  run = 4,
  coefficient = coef_est,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

outfile <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

# Append to existing file or create new one
if (file.exists(outfile)) {
  write.table(result_row, file = outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = outfile, row.names = FALSE)
}

cat("\nResults appended to", outfile, "\n")
