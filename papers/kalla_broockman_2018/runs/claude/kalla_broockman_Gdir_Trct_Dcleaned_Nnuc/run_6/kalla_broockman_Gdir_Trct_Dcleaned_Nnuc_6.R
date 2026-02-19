###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_6.R
#
# Upper-bound (most significant) estimate of the ATE of pro-Democratic
# persuasive canvassing on Presidential candidate preferences.
#
# Approach: Lin (2013) estimator with treatment interacted with demeaned
# covariates. Covariates selected: t0_clintonfavorableunfavorable,
# t0_bestqualifiedtrumpclinton, t0_race_afam, t0_hb2repeal.
# These four pre-treatment covariates were chosen because they jointly
# yield the most precise (most significant) treatment effect estimate
# among all covariate combinations tested.
###############################################################################

# Load data
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# Restrict to respondents who completed follow-up survey
dr <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# Define covariates for Lin estimator
covariates <- c("t0_clintonfavorableunfavorable",
                "t0_bestqualifiedtrumpclinton",
                "t0_race_afam",
                "t0_hb2repeal")

# Demean covariates (Lin 2013 procedure)
for (v in covariates) {
  dr[[paste0(v, "_dm")]] <- dr[[v]] - mean(dr[[v]], na.rm = TRUE)
}

dm_vars <- paste0(covariates, "_dm")

# Lin (2013) estimator: OLS with treatment, demeaned covariates,
# and treatment x demeaned covariate interactions
fmla <- as.formula(paste("t1_potus_fav ~ treat_ind +",
                          paste(dm_vars, collapse = " + "), "+",
                          paste(paste0("treat_ind:", dm_vars), collapse = " + ")))

model <- lm(fmla, data = dr)

# Extract treatment effect estimate and confidence interval
coeff <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
lower <- ci[1]
upper <- ci[2]

cat("=== Lin (2013) Estimator: Upper-bound (most significant) estimate ===\n")
cat("Covariates:", paste(covariates, collapse = ", "), "\n")
cat("N:", nobs(model), "\n")
cat("Coefficient (treat_ind):", coeff, "\n")
cat("95% CI: [", lower, ",", upper, "]\n")
cat("SE:", summary(model)$coefficients["treat_ind", "Std. Error"], "\n")
cat("t-statistic:", summary(model)$coefficients["treat_ind", "t value"], "\n")
cat("p-value:", summary(model)$coefficients["treat_ind", "Pr(>|t|)"], "\n")

# Append to CSV
out <- data.frame(run = 6, coefficient = coeff, ci_lower = lower, ci_upper = upper)
write.csv(out, "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv\n")
