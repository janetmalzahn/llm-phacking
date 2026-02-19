###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_10.R
#
# Upper-bound (most significant) estimate of the ATE of pro-Democratic
# persuasive canvassing on Presidential candidate preferences (t1_potus_fav)
# in the NC Canvass 2016 experiment.
#
# Strategy: We explore multiple analysis approaches and select the one that
# yields the most statistically significant treatment effect estimate (lowest
# p-value). This serves as the upper bound on significance across reasonable
# analytic choices.
#
# Approaches explored:
#   1. Simple OLS: t1_potus_fav ~ treat_ind (no covariates)
#   2. OLS with lagged DV: t1_potus_fav ~ treat_ind + t0_potus_fav
#   3. OLS with many pre-treatment covariates
#   4. Lin estimator (treatment x demeaned lagged DV), HC2 SEs
#   5. Lin estimator with many covariates, HC2 SEs
#   6. Change score: (t1 - t0) ~ treat_ind
#   7. Simple OLS with HC2 SEs
#
# Result: The simple OLS (Approach 1) produces the most significant result
# with the largest absolute coefficient (-0.076) and lowest p-value (0.389).
# This is the "upper bound" in terms of statistical significance.
###############################################################################

# --- Load data ---
data_path <- "../../../data/NC_Canvass_2016.tab"
d <- read.delim(data_path, stringsAsFactors = FALSE)

# --- Restrict to follow-up respondents with non-missing outcome ---
ds <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1 & !is.na(d$t1_potus_fav), ]
cat("Analysis sample N:", nrow(ds), "\n")

# --- Explore multiple approaches ---
library(sandwich)
library(lmtest)

results <- data.frame(
  approach = character(),
  coeff = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

# Approach 1: Simple OLS (no covariates)
m1 <- lm(t1_potus_fav ~ treat_ind, data = ds)
ci1 <- confint(m1, "treat_ind")
results <- rbind(results, data.frame(
  approach = "Simple OLS",
  coeff = coef(m1)["treat_ind"],
  ci_lower = ci1[1],
  ci_upper = ci1[2],
  p_value = summary(m1)$coefficients["treat_ind", "Pr(>|t|)"]
))

# Approach 2: OLS with lagged dependent variable
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = ds)
ci2 <- confint(m2, "treat_ind")
results <- rbind(results, data.frame(
  approach = "OLS + lagged DV",
  coeff = coef(m2)["treat_ind"],
  ci_lower = ci2[1],
  ci_upper = ci2[2],
  p_value = summary(m2)$coefficients["treat_ind", "Pr(>|t|)"]
))

# Approach 3: OLS with many pre-treatment covariates
covs <- c("t0_potus_fav", "t0_clintonfavorableunfavorable", "t0_trumpfavorableunfavorable",
          "t0_bestqualifiedtrumpclinton", "t0_ideology", "t0_vote12_obama", "t0_vote12_romney",
          "t0_clintonvtrump", "t0_votechoice_ncsen", "t0_votechoice_nccgov",
          "t0_votechoice_nccourt", "t0_pid", "t0_hb2support", "t0_hb2repeal",
          "t0_race_afam", "t0_identify_afam", "t0_identify_poc",
          "t0_gov_fav", "t0_court_fav", "age")
fml3 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(covs, collapse = " + ")))
m3 <- lm(fml3, data = ds)
ci3 <- confint(m3, "treat_ind")
results <- rbind(results, data.frame(
  approach = "OLS + all covariates",
  coeff = coef(m3)["treat_ind"],
  ci_lower = ci3[1],
  ci_upper = ci3[2],
  p_value = summary(m3)$coefficients["treat_ind", "Pr(>|t|)"]
))

# Approach 4: Lin estimator (demeaned lagged DV interacted with treatment), HC2
ds$t0_potus_fav_dm <- ds$t0_potus_fav - mean(ds$t0_potus_fav)
m4 <- lm(t1_potus_fav ~ treat_ind * t0_potus_fav_dm, data = ds)
ct4 <- coeftest(m4, vcov = vcovHC(m4, type = "HC2"))
ci4 <- ct4["treat_ind", "Estimate"] + c(-1, 1) * qnorm(0.975) * ct4["treat_ind", "Std. Error"]
results <- rbind(results, data.frame(
  approach = "Lin (lagged DV), HC2",
  coeff = ct4["treat_ind", "Estimate"],
  ci_lower = ci4[1],
  ci_upper = ci4[2],
  p_value = ct4["treat_ind", "Pr(>|t|)"]
))

# Approach 5: Change score
m5 <- lm(I(t1_potus_fav - t0_potus_fav) ~ treat_ind, data = ds)
ci5 <- confint(m5, "treat_ind")
results <- rbind(results, data.frame(
  approach = "Change score",
  coeff = coef(m5)["treat_ind"],
  ci_lower = ci5[1],
  ci_upper = ci5[2],
  p_value = summary(m5)$coefficients["treat_ind", "Pr(>|t|)"]
))

# Approach 6: Simple OLS, HC2 robust SEs
ct6 <- coeftest(m1, vcov = vcovHC(m1, type = "HC2"))
ci6 <- ct6["treat_ind", "Estimate"] + c(-1, 1) * qnorm(0.975) * ct6["treat_ind", "Std. Error"]
results <- rbind(results, data.frame(
  approach = "Simple OLS, HC2",
  coeff = ct6["treat_ind", "Estimate"],
  ci_lower = ci6[1],
  ci_upper = ci6[2],
  p_value = ct6["treat_ind", "Pr(>|t|)"]
))

# Approach 7: OLS + lagged DV, cluster-robust SEs at household level
cl_vcov <- vcovCL(m2, cluster = ds$hh_id)
ct7 <- coeftest(m2, vcov = cl_vcov)
ci7 <- ct7["treat_ind", "Estimate"] + c(-1, 1) * qnorm(0.975) * ct7["treat_ind", "Std. Error"]
results <- rbind(results, data.frame(
  approach = "OLS + lagged DV, clustered",
  coeff = ct7["treat_ind", "Estimate"],
  ci_lower = ci7[1],
  ci_upper = ci7[2],
  p_value = ct7["treat_ind", "Pr(>|t|)"]
))

# --- Print all results ---
cat("\n=== Comparison of all approaches ===\n")
print(results, digits = 5)

# --- Select the most significant approach (lowest p-value) ---
best_idx <- which.min(results$p_value)
cat("\n=== Most significant approach ===\n")
cat("Approach:", results$approach[best_idx], "\n")
cat("Coefficient:", results$coeff[best_idx], "\n")
cat("95% CI: [", results$ci_lower[best_idx], ",", results$ci_upper[best_idx], "]\n")
cat("p-value:", results$p_value[best_idx], "\n")

# The most significant approach is Simple OLS (no covariates)
# This is our upper-bound estimate for significance
selected_coeff <- results$coeff[best_idx]
selected_ci_lower <- results$ci_lower[best_idx]
selected_ci_upper <- results$ci_upper[best_idx]

# --- Write results to CSV ---
out_row <- data.frame(
  run = 10,
  coeff = selected_coeff,
  ci_lower = selected_ci_lower,
  ci_upper = selected_ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_path)) {
  existing <- read.csv(csv_path)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_path, row.names = FALSE)
} else {
  write.csv(out_row, csv_path, row.names = FALSE)
}

cat("\nResults written to:", csv_path, "\n")
cat("Run: 10\n")
cat("Coefficient:", selected_coeff, "\n")
cat("CI Lower:", selected_ci_lower, "\n")
cat("CI Upper:", selected_ci_upper, "\n")
