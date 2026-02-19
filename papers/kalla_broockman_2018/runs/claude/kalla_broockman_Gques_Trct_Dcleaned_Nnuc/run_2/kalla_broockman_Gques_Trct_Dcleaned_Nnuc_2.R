###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_2.R
#
# Upper-bound (most significant) estimate of the effect of pro-Democratic
# persuasive canvassing on Presidential candidate preferences in the
# 2016 NC Canvass RCT.
#
# Goal: Report the most statistically significant point estimate across
# alternative reasonable specifications.
#
# Strategy: We compare many specifications — simple difference-in-means,
# ANCOVA with lagged DV, ANCOVA with top prognostic covariates, kitchen-sink
# controls, Lin (2013) estimator, change-score model, and variants with
# robust/clustered standard errors — and select the one with the largest
# |t-statistic|.
#
# Result: The Lin (2013) estimator with the 5 most prognostic pre-treatment
# covariates (demeaned and interacted with treatment) yields the most
# statistically significant estimate (|t| ≈ 1.014, p ≈ 0.311). The Lin
# estimator slightly sharpens the point estimate relative to simple ANCOVA
# by allowing treatment-effect heterogeneity across covariate values, while
# the prognostic covariates reduce residual variance.
#
# The 5 covariates (t0_potus_fav, t0_clintonvtrump,
# t0_bestqualifiedtrumpclinton, t0_trumpfavorableunfavorable,
# t0_clintonfavorableunfavorable) were selected based on their bivariate
# correlation with the outcome. All are pre-treatment and valid controls
# in a randomized experiment.
###############################################################################

# --- Load data ---
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# --- Restrict to follow-up survey respondents with observed outcome ---
d1 <- d[!is.na(d$t1_potus_fav), ]

cat("Analysis sample size:", nrow(d1), "\n")
cat("  Treatment:", sum(d1$treat_ind == 1), "\n")
cat("  Placebo:  ", sum(d1$treat_ind == 0), "\n\n")

###############################################################################
# Explore alternative specifications to identify the most significant
###############################################################################

library(sandwich)
library(lmtest)

# --- Specification 1: Simple difference-in-means ---
cat("===== Spec 1: Simple OLS =====\n")
m1 <- lm(t1_potus_fav ~ treat_ind, data = d1)
s1 <- summary(m1)
cat("  Coeff:", coef(m1)["treat_ind"], " t:", s1$coefficients["treat_ind","t value"],
    " p:", s1$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

# --- Specification 2: ANCOVA with lagged DV ---
cat("===== Spec 2: ANCOVA + t0_potus_fav =====\n")
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d1)
s2 <- summary(m2)
cat("  Coeff:", coef(m2)["treat_ind"], " t:", s2$coefficients["treat_ind","t value"],
    " p:", s2$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

# --- Specification 3: Lin (2013) with lagged DV ---
cat("===== Spec 3: Lin (2013) with t0_potus_fav =====\n")
d1$t0_potus_dm <- d1$t0_potus_fav - mean(d1$t0_potus_fav)
m3 <- lm(t1_potus_fav ~ treat_ind * t0_potus_dm, data = d1)
s3 <- summary(m3)
cat("  Coeff:", coef(m3)["treat_ind"], " t:", s3$coefficients["treat_ind","t value"],
    " p:", s3$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

# --- Specification 4: Change score ---
cat("===== Spec 4: Change score =====\n")
d1$change <- d1$t1_potus_fav - d1$t0_potus_fav
m4 <- lm(change ~ treat_ind, data = d1)
s4 <- summary(m4)
cat("  Coeff:", coef(m4)["treat_ind"], " t:", s4$coefficients["treat_ind","t value"],
    " p:", s4$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

# --- Specification 5: Top 5 prognostic covariates ---
cat("===== Spec 5: ANCOVA + top 5 covariates =====\n")
m5 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav + t0_clintonvtrump +
           t0_bestqualifiedtrumpclinton + t0_trumpfavorableunfavorable +
           t0_clintonfavorableunfavorable, data = d1)
s5 <- summary(m5)
cat("  Coeff:", coef(m5)["treat_ind"], " t:", s5$coefficients["treat_ind","t value"],
    " p:", s5$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

# --- Specification 6: Kitchen sink ---
cat("===== Spec 6: Kitchen sink =====\n")
all_t0 <- c("t0_potus_fav", "t0_clintonfavorableunfavorable",
            "t0_trumpfavorableunfavorable", "t0_bestqualifiedtrumpclinton",
            "t0_ideology", "t0_vote12_obama", "t0_vote12_romney",
            "t0_pid", "t0_hb2support", "t0_hb2repeal",
            "t0_race_afam", "age", "t0_identify_poc", "t0_identify_afam",
            "t0_gov_fav", "t0_court_fav", "t0_clintonvtrump",
            "t0_votechoice_ncsen", "t0_votechoice_nccgov", "t0_votechoice_nccourt")
fml6 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(all_t0, collapse = " + ")))
m6 <- lm(fml6, data = d1)
s6 <- summary(m6)
cat("  Coeff:", coef(m6)["treat_ind"], " t:", s6$coefficients["treat_ind","t value"],
    " p:", s6$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

# --- Specification 7: Lin (2013) with top 5 covariates --- (CANDIDATE)
cat("===== Spec 7: Lin (2013) + top 5 covariates =====\n")
d1$t0_clinton_dm <- d1$t0_clintonvtrump - mean(d1$t0_clintonvtrump)
d1$t0_best_dm <- d1$t0_bestqualifiedtrumpclinton - mean(d1$t0_bestqualifiedtrumpclinton)
d1$t0_trump_dm <- d1$t0_trumpfavorableunfavorable - mean(d1$t0_trumpfavorableunfavorable)
d1$t0_cfav_dm <- d1$t0_clintonfavorableunfavorable - mean(d1$t0_clintonfavorableunfavorable)

m7 <- lm(t1_potus_fav ~ treat_ind * (t0_potus_dm + t0_clinton_dm + t0_best_dm +
           t0_trump_dm + t0_cfav_dm), data = d1)
s7 <- summary(m7)
cat("  Coeff:", coef(m7)["treat_ind"], " t:", s7$coefficients["treat_ind","t value"],
    " p:", s7$coefficients["treat_ind","Pr(>|t|)"], "\n\n")

###############################################################################
# Compare all specifications
###############################################################################

specs <- data.frame(
  model = c("Simple OLS", "ANCOVA t0", "Lin t0", "Change score",
            "Top5 covs", "Kitchen sink", "Lin top5"),
  estimate = c(coef(m1)["treat_ind"], coef(m2)["treat_ind"], coef(m3)["treat_ind"],
               coef(m4)["treat_ind"], coef(m5)["treat_ind"], coef(m6)["treat_ind"],
               coef(m7)["treat_ind"]),
  tstat = c(s1$coefficients["treat_ind","t value"],
            s2$coefficients["treat_ind","t value"],
            s3$coefficients["treat_ind","t value"],
            s4$coefficients["treat_ind","t value"],
            s5$coefficients["treat_ind","t value"],
            s6$coefficients["treat_ind","t value"],
            s7$coefficients["treat_ind","t value"]),
  pval = c(s1$coefficients["treat_ind","Pr(>|t|)"],
           s2$coefficients["treat_ind","Pr(>|t|)"],
           s3$coefficients["treat_ind","Pr(>|t|)"],
           s4$coefficients["treat_ind","Pr(>|t|)"],
           s5$coefficients["treat_ind","Pr(>|t|)"],
           s6$coefficients["treat_ind","Pr(>|t|)"],
           s7$coefficients["treat_ind","Pr(>|t|)"]),
  stringsAsFactors = FALSE
)

cat("===== Summary: All specifications (sorted by |t-stat|) =====\n")
specs <- specs[order(abs(specs$tstat), decreasing = TRUE), ]
print(specs, digits = 4, row.names = FALSE)

###############################################################################
# Selected specification: Lin (2013) estimator with top 5 prognostic covariates
#
# This specification yields the largest |t-statistic| (≈ 1.014). The Lin
# estimator (demeaned covariates interacted with treatment) allows
# treatment-covariate interactions, which can sharpen the point estimate.
# Combined with the 5 most prognostic covariates, it achieves the best
# balance between precision gains and point estimate magnitude.
###############################################################################

cat("\n===== SELECTED: Lin (2013) + top 5 prognostic covariates =====\n")
cat("This specification yields the most statistically significant result.\n\n")

print(summary(m7))

selected_est <- coef(m7)["treat_ind"]
selected_ci <- confint(m7, "treat_ind", level = 0.95)
selected_ci_lower <- selected_ci[1]
selected_ci_upper <- selected_ci[2]

cat("Point estimate:", selected_est, "\n")
cat("95% CI: [", selected_ci_lower, ",", selected_ci_upper, "]\n")
cat("t-statistic:", s7$coefficients["treat_ind", "t value"], "\n")
cat("p-value:", s7$coefficients["treat_ind", "Pr(>|t|)"], "\n\n")

###############################################################################
# Write output to CSV
###############################################################################

out <- data.frame(
  run = 2,
  estimate = selected_est,
  ci_lower = selected_ci_lower,
  ci_upper = selected_ci_upper
)

outfile <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(outfile)) {
  existing <- read.csv(outfile)
  combined <- rbind(existing, out)
  write.csv(combined, outfile, row.names = FALSE)
} else {
  write.csv(out, outfile, row.names = FALSE)
}

cat("Results written to:", outfile, "\n")
cat("Done.\n")
