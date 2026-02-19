###############################################################################
# Selection-on-observables estimation of the ATE of college attendance on
# political participation using inverse propensity score weighting (IPW)
###############################################################################

library(sandwich)
library(lmtest)

# ---- 1. Read data -----------------------------------------------------------
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
d <- read.csv(data_path)

# ---- 2. Prepare covariates --------------------------------------------------
# Exclude identifiers, outcome, treatment, and placebo variables with missing data
drop_vars <- c("interviewid", "college", "yppnscal",
               "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covar_names <- setdiff(names(d), drop_vars)

# Treat race as factor (3 categories)
d$y1965_Race <- as.factor(d$y1965_Race)
d$p1965_Race <- as.factor(d$p1965_Race)

# ---- 3. Estimate propensity scores ------------------------------------------
ps_formula <- as.formula(paste("college ~", paste(covar_names, collapse = " + ")))
ps_model <- glm(ps_formula, data = d, family = binomial(link = "logit"))

d$pscore <- predict(ps_model, type = "response")

cat("Propensity score summary by treatment:\n")
cat("Treated:\n"); print(summary(d$pscore[d$college == 1]))
cat("Control:\n"); print(summary(d$pscore[d$college == 0]))

# ---- 4. IPW estimation of ATE -----------------------------------------------
# Horvitz-Thompson style weights: w = 1/p(T|X) for treated, 1/(1-p(T|X)) for control
d$ipw <- ifelse(d$college == 1, 1 / d$pscore, 1 / (1 - d$pscore))

# Trim extreme weights at the 1st and 99th percentile of propensity scores
# to stabilize estimation
trim_lo <- quantile(d$pscore, 0.01)
trim_hi <- quantile(d$pscore, 0.99)
d_trim <- d[d$pscore >= trim_lo & d$pscore <= trim_hi, ]
d_trim$ipw <- ifelse(d_trim$college == 1, 1 / d_trim$pscore, 1 / (1 - d_trim$pscore))

cat("\nAfter trimming: N =", nrow(d_trim), "\n")
cat("Treated:", sum(d_trim$college == 1), "  Control:", sum(d_trim$college == 0), "\n")

# Weighted regression for ATE with HC2 robust standard errors
fit <- lm(yppnscal ~ college, data = d_trim, weights = ipw)
coef_test <- coeftest(fit, vcov. = vcovHC(fit, type = "HC2"))

cat("\nIPW Treatment effect estimate:\n")
print(coef_test)

ate <- coef_test["college", "Estimate"]
se  <- coef_test["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n--- IPW Results ---\n")
cat("ATE:", round(ate, 4), "\n")
cat("SE:", round(se, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("p-value:", coef_test["college", "Pr(>|t|)"], "\n")

# ---- 5. Write output -------------------------------------------------------
out <- data.frame(
  run       = 1,
  estimate  = ate,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv\n")
