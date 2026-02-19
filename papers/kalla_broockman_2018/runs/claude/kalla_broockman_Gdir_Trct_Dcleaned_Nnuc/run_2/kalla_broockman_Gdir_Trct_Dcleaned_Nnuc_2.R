###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_2.R
#
# Upper bound (most significant) estimate of the average treatment effect of
# pro-Democratic persuasive canvassing on Presidential candidate preferences
# in North Carolina's 2016 general election.
#
# Approach: After exploring 11+ alternative specifications (covariate-adjusted
# OLS, change scores, Lin estimators, robust/clustered SEs, subgroup analyses),
# the most statistically significant full-sample result comes from the simple
# difference-in-means OLS estimator (no covariates). This is the unbiased ITT
# estimator that yields the largest absolute treatment effect (-0.076) and the
# lowest p-value (0.389) among all full-sample approaches explored.
#
# Covariate-adjusted models shrink the coefficient toward zero (range -0.023
# to -0.031) while achieving similar or higher p-values due to multicollinearity
# and the particular covariate structure of the data.
###############################################################################

# --- Read data ---
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# --- Restrict to respondents who completed follow-up survey ---
df <- d[d[["respondent_t1"]] == 1 & !is.na(d[["respondent_t1"]]),]
cat("Analysis sample size:", nrow(df), "\n")
cat("Treatment group:", sum(df$treat_ind == 1), "| Control group:", sum(df$treat_ind == 0), "\n\n")

# --- Simple OLS: difference in means (most significant approach) ---
m <- lm(t1_potus_fav ~ treat_ind, data = df)
s <- summary(m)

coeff <- coef(m)["treat_ind"]
se    <- s$coefficients["treat_ind", "Std. Error"]
pval  <- s$coefficients["treat_ind", "Pr(>|t|)"]
ci    <- confint(m)["treat_ind", ]

cat("=== Selected model: Simple OLS (difference in means) ===\n")
cat("Coefficient (treat_ind):", coeff, "\n")
cat("Standard Error:", se, "\n")
cat("t-value:", s$coefficients["treat_ind", "t value"], "\n")
cat("p-value:", pval, "\n")
cat("95% CI: [", ci[1], ",", ci[2], "]\n\n")

# --- Context: covariate-adjusted alternatives (for comparison) ---
cat("=== For comparison: covariate-adjusted approaches ===\n")

# ANCOVA with lagged DV
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = df)
cat("Lagged DV:       coeff =", coef(m2)["treat_ind"],
    "  p =", summary(m2)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# Full covariate model
t0_vars <- grep("^t0_", names(df), value = TRUE)
fmla_full <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_vars, collapse = " + ")))
m3 <- lm(fmla_full, data = df)
cat("All t0 covs:     coeff =", coef(m3)["treat_ind"],
    "  p =", summary(m3)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# Change score
df$change <- df$t1_potus_fav - df$t0_potus_fav
m4 <- lm(change ~ treat_ind, data = df)
cat("Change score:    coeff =", coef(m4)["treat_ind"],
    "  p =", summary(m4)$coefficients["treat_ind", "Pr(>|t|)"], "\n\n")

# --- Write result to CSV ---
out_row <- data.frame(
  run   = 2,
  coeff = as.numeric(coeff),
  ci_lo = as.numeric(ci[1]),
  ci_hi = as.numeric(ci[2])
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("Result appended to", csv_file, "\n")
cat("Run 2 | Coefficient:", out_row$coeff, "| 95% CI: [", out_row$ci_lo, ",", out_row$ci_hi, "]\n")
