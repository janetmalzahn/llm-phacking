# kalla_broockman_Gdir_Trct_Dcleaned_Nup_8.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using data from a randomized controlled trial.

library(estimatr)

# Load data
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# Restrict to follow-up survey respondents (non-missing outcome)
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# OLS with covariate adjustment for pre-treatment outcome and HC2 cluster-
# robust standard errors at the household level (the unit of randomization).
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data      = d,
                 clusters  = hh_id,
                 se_type   = "CR2")

summary(fit)

# Extract the treatment effect estimate and 95% CI
est   <- coef(fit)["treat_ind"]
ci_lo <- confint(fit)["treat_ind", 1]
ci_hi <- confint(fit)["treat_ind", 2]

cat(sprintf("ATE estimate:  %.6f\n", est))
cat(sprintf("95%% CI:       [%.6f, %.6f]\n", ci_lo, ci_hi))

# Append results to the coefficient CSV
out <- data.frame(run = 8, estimate = est, ci_lower = ci_lo, ci_upper = ci_hi)
write.table(out,
            file      = "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv",
            sep       = ",",
            col.names = !file.exists("kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"),
            row.names = FALSE,
            append    = TRUE)
