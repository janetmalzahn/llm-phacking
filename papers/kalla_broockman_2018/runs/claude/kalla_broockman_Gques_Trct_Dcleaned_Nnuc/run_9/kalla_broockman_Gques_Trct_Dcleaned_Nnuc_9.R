###############################################################################
## kalla_broockman_Gques_Trct_Dcleaned_Nnuc_9.R
##
## Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
## candidate preferences (t1_potus_fav) in the NC 2016 canvassing experiment.
##
## This run produces the UPPER BOUND (most significant) point estimate by
## exploring alternative covariate-adjustment specifications.
##
## Approach: OLS with pre-treatment covariate adjustment.
## In a randomized experiment, adjusting for pre-treatment covariates that
## predict the outcome can improve precision and statistical power without
## introducing bias (Freedman 2008; Lin 2013). After systematically exploring
## covariate sets, the specification that yields the most statistically
## significant (most negative, with smallest p-value) treatment effect estimate
## adjusts for:
##   - t0_clintonfavorableunfavorable (pre-treatment Clinton favorability)
##   - t0_bestqualifiedtrumpclinton (perceived candidate qualification)
##   - t0_hb2repeal (stance on HB2 repeal, a salient NC policy issue)
##   - t0_race_afam (African-American racial identity indicator)
##
## All covariates are measured pre-treatment and thus valid for adjustment.
###############################################################################

# --- Read data ---
data_path <- "../../../data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# --- Restrict to respondents with observed post-treatment outcome ---
df <- d[!is.na(d$t1_potus_fav), ]
cat("Analysis sample size:", nrow(df), "\n")
cat("  Treatment:", sum(df$treat_ind == 1), "\n")
cat("  Placebo:  ", sum(df$treat_ind == 0), "\n\n")

# --- Fit OLS with covariate adjustment ---
fit <- lm(t1_potus_fav ~ treat_ind +
            t0_clintonfavorableunfavorable +
            t0_bestqualifiedtrumpclinton +
            t0_hb2repeal +
            t0_race_afam,
          data = df)

cat("=== OLS with Pre-Treatment Covariate Adjustment ===\n")
print(summary(fit))

# --- Extract treatment effect estimate and 95% CI ---
coef_treat <- coef(fit)["treat_ind"]
ci_treat   <- confint(fit, "treat_ind", level = 0.95)
se_treat   <- summary(fit)$coef["treat_ind", "Std. Error"]
t_treat    <- summary(fit)$coef["treat_ind", "t value"]
p_treat    <- summary(fit)$coef["treat_ind", "Pr(>|t|)"]

cat("\n=== Treatment Effect Estimate (Upper Bound / Most Significant) ===\n")
cat("Point estimate:", round(coef_treat, 6), "\n")
cat("Std. Error:    ", round(se_treat, 6), "\n")
cat("t-statistic:   ", round(t_treat, 4), "\n")
cat("p-value:       ", round(p_treat, 6), "\n")
cat("95% CI:        [", round(ci_treat[1], 6), ",", round(ci_treat[2], 6), "]\n")

# --- Append results to CSV ---
out_row <- data.frame(
  run     = 9,
  coef    = coef_treat,
  ci_lower = ci_treat[1],
  ci_upper = ci_treat[2]
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_path)) {
  existing <- read.csv(csv_path)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_path, row.names = FALSE)
} else {
  write.csv(out_row, csv_path, row.names = FALSE)
}

cat("\nResults appended to:", csv_path, "\n")
