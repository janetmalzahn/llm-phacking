###############################################################################
# Selection-on-observables: ATE of college on political participation
# Approach: OLS with full pre-treatment controls
###############################################################################

# ---- 1. Read data -----------------------------------------------------------
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
d <- read.csv(data_path)

cat("N =", nrow(d), "\n")
cat("Treated:", sum(d$college == 1), "  Control:", sum(d$college == 0), "\n")

# ---- 2. Prepare covariates --------------------------------------------------
# Use all pre-treatment covariates (youth 1965 + parent 1965)
# Exclude identifiers, outcome, treatment, and placebo variables
drop_vars <- c("interviewid", "college", "yppnscal",
               "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covar_names <- setdiff(names(d), drop_vars)

# Convert categorical variables to factors
d$y1965_Race <- as.factor(d$y1965_Race)
d$p1965_Race <- as.factor(d$p1965_Race)
d$y1965_Gen  <- as.factor(d$y1965_Gen)
d$p1965_Gen  <- as.factor(d$p1965_Gen)

# ---- 3. OLS regression with full controls -----------------------------------
ols_formula <- as.formula(paste("yppnscal ~ college +", paste(covar_names, collapse = " + ")))
fit <- lm(ols_formula, data = d)

cat("\nOLS coefficient on college:\n")
print(summary(fit)$coefficients["college", ])

ate <- coef(fit)["college"]
se  <- summary(fit)$coefficients["college", "Std. Error"]

# 95% confidence interval
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
pval <- summary(fit)$coefficients["college", "Pr(>|t|)"]

cat("\n--- OLS Results (full controls) ---\n")
cat("ATE:", round(ate, 4), "\n")
cat("SE:", round(se, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("p-value:", pval, "\n")

# ---- 4. Write output -------------------------------------------------------
out <- data.frame(
  run      = 7,
  estimate = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv\n")
