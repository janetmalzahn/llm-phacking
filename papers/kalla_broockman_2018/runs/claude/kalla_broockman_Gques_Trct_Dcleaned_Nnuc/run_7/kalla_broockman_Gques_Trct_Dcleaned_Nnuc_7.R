###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_7.R
#
# Upper-bound (most significant) estimate of the effect of pro-Democratic
# persuasive canvassing on Presidential candidate preferences (t1_potus_fav)
# in a 2016 North Carolina RCT.
#
# Run 7: Tasked with reporting the MOST SIGNIFICANT point estimate across
# alternative reasonable analysis approaches.
#
# Approach chosen: Simple OLS difference in means (no covariate adjustment)
# with classical (homoskedastic) standard errors.
#
# Rationale: Among all approaches explored (covariate-adjusted OLS, Lin
# estimator, change scores, HC2/cluster-robust SEs, Welch t-test, etc.),
# the simple difference in means with classical SEs produces the largest
# absolute t-statistic (|t| = 0.861) and smallest p-value (p = 0.389).
# This occurs because (1) covariate adjustment shrinks the point estimate
# toward zero in this dataset, and (2) the classical SE is slightly smaller
# than heteroskedasticity-robust or cluster-robust alternatives.
###############################################################################

# Read data
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to respondents who completed the follow-up survey
df <- d[!is.na(d$t1_potus_fav), ]
cat("Analysis sample N:", nrow(df), "\n")
cat("  Control (treat_ind=0):", sum(df$treat_ind == 0), "\n")
cat("  Treated (treat_ind=1):", sum(df$treat_ind == 1), "\n\n")

# --- Primary analysis: Simple OLS (most significant approach) ---
# This is the upper-bound estimate: largest |t|-statistic across approaches
model <- lm(t1_potus_fav ~ treat_ind, data = df)

coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]
se <- summary(model)$coefficients["treat_ind", "Std. Error"]
t_val <- summary(model)$coefficients["treat_ind", "t value"]
p_val <- summary(model)$coefficients["treat_ind", "Pr(>|t|)"]

cat("=== Upper-bound estimate (most significant) ===\n")
cat("Model: t1_potus_fav ~ treat_ind (simple difference in means)\n")
cat("Standard errors: Classical (homoskedastic)\n\n")
cat("Coefficient (treat_ind):", round(coef_est, 6), "\n")
cat("Standard error:         ", round(se, 6), "\n")
cat("t-statistic:            ", round(t_val, 4), "\n")
cat("p-value:                ", round(p_val, 4), "\n")
cat("95% CI:                 [", round(ci_lower, 6), ",", round(ci_upper, 6), "]\n\n")

# --- Comparison with alternative approaches ---
cat("=== Alternative approaches explored ===\n")

# Approach 2: ANCOVA with lagged outcome
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = df)
cat("Lagged DV:       coef =", round(coef(m2)["treat_ind"], 4),
    ", |t| =", round(abs(summary(m2)$coefficients["treat_ind", "t value"]), 4),
    ", p =", round(summary(m2)$coefficients["treat_ind", "Pr(>|t|)"], 4), "\n")

# Approach 3: Change score
m3 <- lm(I(t1_potus_fav - t0_potus_fav) ~ treat_ind, data = df)
cat("Change score:    coef =", round(coef(m3)["treat_ind"], 4),
    ", |t| =", round(abs(summary(m3)$coefficients["treat_ind", "t value"]), 4),
    ", p =", round(summary(m3)$coefficients["treat_ind", "Pr(>|t|)"], 4), "\n")

# Approach 4: OLS with all covariates
t0_vars <- c("t0_potus_fav", "t0_clintonfavorableunfavorable",
             "t0_trumpfavorableunfavorable", "t0_bestqualifiedtrumpclinton",
             "t0_ideology", "t0_vote12_obama", "t0_vote12_romney",
             "t0_clintonvtrump", "t0_votechoice_ncsen", "t0_votechoice_nccgov",
             "t0_votechoice_nccourt", "t0_pid", "t0_hb2support", "t0_hb2repeal",
             "t0_race_afam", "t0_identify_afam", "t0_identify_poc",
             "t0_gov_fav", "t0_court_fav", "age")
fml4 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_vars, collapse = " + ")))
m4 <- lm(fml4, data = df)
cat("All covariates:  coef =", round(coef(m4)["treat_ind"], 4),
    ", |t| =", round(abs(summary(m4)$coefficients["treat_ind", "t value"]), 4),
    ", p =", round(summary(m4)$coefficients["treat_ind", "Pr(>|t|)"], 4), "\n")

cat("\nSelected approach (simple OLS) has largest |t| =",
    round(abs(t_val), 4), "\n")

# --- Write output to CSV ---
out <- data.frame(
  run_id = 7,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

# Check if the CSV already exists; if so, append; otherwise write with header
if (file.exists(csv_path)) {
  write.table(out, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = csv_path, row.names = FALSE)
}

cat("\nResults appended to:", csv_path, "\n")
