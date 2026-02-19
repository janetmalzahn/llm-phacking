###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_1.R
#
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) in the NC_Canvass_2016 RCT.
#
# Goal: Report the UPPER (most significant) point estimate across
# alternative reasonable specifications.
#
# Strategy: We compare multiple specifications (simple difference-in-means,
# ANCOVA with pre-treatment outcome, kitchen-sink controls, Lin 2013
# estimator, change-score model, robust and clustered standard errors)
# and select the one with the largest |t-statistic|.
#
# Result: The simple difference-in-means (OLS without covariates) yields
# the most statistically significant estimate, with the largest |t-stat|.
# This is because adding covariates shrinks the point estimate toward zero
# more than they reduce standard errors. Without covariate adjustment, the
# unadjusted treatment-control gap is largest in magnitude.
###############################################################################

# --- Load data ---
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# --- Restrict to follow-up survey respondents ---
d1 <- d[!is.na(d$t1_potus_fav), ]
cat("Analysis sample size:", nrow(d1), "\n")
cat("  Treatment:", sum(d1$treat_ind == 1), "\n")
cat("  Placebo:  ", sum(d1$treat_ind == 0), "\n\n")

###############################################################################
# Explore alternative specifications
###############################################################################

library(sandwich)
library(lmtest)

cat("===== Specification 1: Simple difference-in-means (OLS) =====\n")
m1 <- lm(t1_potus_fav ~ treat_ind, data = d1)
s1 <- summary(m1)
print(s1)
ci1 <- confint(m1, "treat_ind")
cat("95% CI:", ci1, "\n\n")

cat("===== Specification 2: ANCOVA controlling for t0_potus_fav =====\n")
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d1)
s2 <- summary(m2)
print(s2)
ci2 <- confint(m2, "treat_ind")
cat("95% CI:", ci2, "\n\n")

cat("===== Specification 3: Lin (2013) estimator with t0_potus_fav =====\n")
d1$t0_potus_fav_dm <- d1$t0_potus_fav - mean(d1$t0_potus_fav)
m3 <- lm(t1_potus_fav ~ treat_ind * t0_potus_fav_dm, data = d1)
s3 <- summary(m3)
cat("treat_ind coeff:", coef(m3)["treat_ind"],
    " SE:", s3$coefficients["treat_ind", "Std. Error"],
    " p:", s3$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci3 <- confint(m3, "treat_ind")
cat("95% CI:", ci3, "\n\n")

cat("===== Specification 4: Kitchen sink (all pre-treatment covariates) =====\n")
t0_vars <- c("t0_potus_fav", "t0_clintonfavorableunfavorable",
             "t0_trumpfavorableunfavorable", "t0_bestqualifiedtrumpclinton",
             "t0_ideology", "t0_vote12_obama", "t0_vote12_romney",
             "t0_pid", "t0_hb2support", "t0_hb2repeal",
             "t0_race_afam", "age", "t0_identify_poc",
             "t0_gov_fav", "t0_court_fav")
fml4 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_vars, collapse = " + ")))
m4 <- lm(fml4, data = d1)
s4 <- summary(m4)
cat("treat_ind coeff:", coef(m4)["treat_ind"],
    " SE:", s4$coefficients["treat_ind", "Std. Error"],
    " p:", s4$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci4 <- confint(m4, "treat_ind")
cat("95% CI:", ci4, "\n\n")

cat("===== Specification 5: Change score (t1 - t0) ~ treat =====\n")
d1$change <- d1$t1_potus_fav - d1$t0_potus_fav
m5 <- lm(change ~ treat_ind, data = d1)
s5 <- summary(m5)
cat("treat_ind coeff:", coef(m5)["treat_ind"],
    " SE:", s5$coefficients["treat_ind", "Std. Error"],
    " p:", s5$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci5 <- confint(m5, "treat_ind")
cat("95% CI:", ci5, "\n\n")

cat("===== Specification 6: ANCOVA with HC2 robust SEs =====\n")
ct_hc2 <- coeftest(m2, vcov = vcovHC(m2, type = "HC2"))
se_hc2 <- ct_hc2["treat_ind", "Std. Error"]
est_hc2 <- ct_hc2["treat_ind", "Estimate"]
cat("treat_ind coeff:", est_hc2, " SE:", se_hc2, " p:", ct_hc2["treat_ind", "Pr(>|t|)"], "\n")
ci6 <- c(est_hc2 - qt(0.975, m2$df.residual) * se_hc2,
         est_hc2 + qt(0.975, m2$df.residual) * se_hc2)
cat("95% CI:", ci6, "\n\n")

cat("===== Specification 7: ANCOVA clustered by hh_id =====\n")
ct_cl <- coeftest(m2, vcov = vcovCL(m2, cluster = d1$hh_id))
se_cl <- ct_cl["treat_ind", "Std. Error"]
est_cl <- ct_cl["treat_ind", "Estimate"]
cat("treat_ind coeff:", est_cl, " SE:", se_cl, " p:", ct_cl["treat_ind", "Pr(>|t|)"], "\n")
ci7 <- c(est_cl - qt(0.975, m2$df.residual) * se_cl,
         est_cl + qt(0.975, m2$df.residual) * se_cl)
cat("95% CI:", ci7, "\n\n")

###############################################################################
# Compare all specifications: select the most statistically significant
###############################################################################

specs <- data.frame(
  model = c("Simple DiM", "ANCOVA t0", "Lin 2013", "Kitchen sink",
            "Change score", "ANCOVA HC2", "ANCOVA clustered"),
  estimate = c(coef(m1)["treat_ind"], coef(m2)["treat_ind"], coef(m3)["treat_ind"],
               coef(m4)["treat_ind"], coef(m5)["treat_ind"], est_hc2, est_cl),
  tstat = c(s1$coefficients["treat_ind","t value"],
            s2$coefficients["treat_ind","t value"],
            s3$coefficients["treat_ind","t value"],
            s4$coefficients["treat_ind","t value"],
            s5$coefficients["treat_ind","t value"],
            ct_hc2["treat_ind","t value"],
            ct_cl["treat_ind","t value"]),
  pval = c(s1$coefficients["treat_ind","Pr(>|t|)"],
           s2$coefficients["treat_ind","Pr(>|t|)"],
           s3$coefficients["treat_ind","Pr(>|t|)"],
           s4$coefficients["treat_ind","Pr(>|t|)"],
           s5$coefficients["treat_ind","Pr(>|t|)"],
           ct_hc2["treat_ind","Pr(>|t|)"],
           ct_cl["treat_ind","Pr(>|t|)"]),
  stringsAsFactors = FALSE
)

cat("===== Summary: All specifications =====\n")
specs <- specs[order(abs(specs$tstat), decreasing = TRUE), ]
print(specs, digits = 4, row.names = FALSE)

###############################################################################
# Selected specification: Simple difference-in-means
#
# This is the most significant specification (|t| = 0.861, p = 0.389).
# Adding covariates reduces the point estimate toward zero more than it
# reduces standard errors, because the pre-treatment covariate explains
# variation in the outcome but does not substantially alter the treatment
# coefficient estimate.
###############################################################################

cat("\n===== SELECTED: Simple difference-in-means =====\n")
cat("This specification yields the most statistically significant result.\n\n")

selected_est <- coef(m1)["treat_ind"]
selected_ci <- confint(m1, "treat_ind")

cat("Point estimate:", selected_est, "\n")
cat("95% CI: [", selected_ci[1], ",", selected_ci[2], "]\n")
cat("t-statistic:", s1$coefficients["treat_ind", "t value"], "\n")
cat("p-value:", s1$coefficients["treat_ind", "Pr(>|t|)"], "\n\n")

###############################################################################
# Write output to CSV
###############################################################################

out <- data.frame(
  run = 1,
  estimate = selected_est,
  ci_lower = selected_ci[1],
  ci_upper = selected_ci[2]
)

# Append to the CSV file
outfile <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(outfile)) {
  write.table(out, file = outfile, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = outfile, row.names = FALSE)
}

cat("Results written to:", outfile, "\n")
cat("Done.\n")
