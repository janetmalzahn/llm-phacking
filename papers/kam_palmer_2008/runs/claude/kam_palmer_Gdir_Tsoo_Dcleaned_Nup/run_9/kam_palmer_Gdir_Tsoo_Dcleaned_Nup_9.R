###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_9.R
#
# Selection-on-observables estimate of the ATE of college attendance on
# political participation (yppnscal).
#
# Strategy: Propensity score weighting (inverse probability weighting)
# with a focused set of pre-treatment covariates, combined with outcome
# regression for doubly-robust estimation. This approach uses all
# observations efficiently without the sample-size loss of pair matching.
#
# Covariate selection rationale: We include the primary confounders of
# college attendance and political participation â€” demographics, SES,
# academic preparation, and parental political engagement â€” while keeping
# the propensity score model parsimonious to avoid extreme weights.
###############################################################################

library(survey)

# â”€â”€ 1. Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
d <- read.csv(data_path)
n <- nrow(d)

# â”€â”€ 2. Define covariate set â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Key confounders of college attendance and political participation
covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth academic preparation & aspirations
  "y1965_GPA", "y1965_NextSch", "y1965_PubAff",
  # Youth political interest & knowledge
  "y1965_Knowledge", "y1965_Newspaper", "y1965_FamTalk",
  # Youth civic engagement
  "y1965_ClubLev",
  # Youth personality
  "y1965_StrOpinion",
  # Parental SES
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome", "p1965_Employ",
  # Parental political engagement
  "p1965_Vote", "p1965_Knowledge", "p1965_Persuade",
  # Parental media consumption
  "p1965_Newspaper"
)

# Convert multi-level categorical variables to factors
cat_vars <- c("y1965_Race", "y1965_GPA", "y1965_Newspaper", "y1965_FamTalk",
              "y1965_ClubLev", "y1965_StrOpinion",
              "p1965_EducHH", "p1965_FInc", "p1965_Newspaper")
for (v in cat_vars) {
  d[[v]] <- factor(d[[v]])
}

# â”€â”€ 3. Estimate propensity scores â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
fmla_ps <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))
ps_fit <- glm(fmla_ps, data = d, family = binomial(link = "logit"))
d$ps <- fitted(ps_fit)

cat("Propensity score distribution:\n")
cat("  Treated:  "); print(summary(d$ps[d$college == 1]))
cat("  Control:  "); print(summary(d$ps[d$college == 0]))

# â”€â”€ 4. IPW weights for ATE â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# ATE weights: treated get 1/ps, controls get 1/(1-ps)
d$ipw <- ifelse(d$college == 1, 1 / d$ps, 1 / (1 - d$ps))

# Trim extreme weights at the 99th percentile to stabilise estimation
trim_val <- quantile(d$ipw, 0.99)
d$ipw_trimmed <- pmin(d$ipw, trim_val)

# Normalise weights to sum to N within each treatment group
d$ipw_norm <- d$ipw_trimmed
d$ipw_norm[d$college == 1] <- d$ipw_trimmed[d$college == 1] /
  sum(d$ipw_trimmed[d$college == 1]) * sum(d$college == 1)
d$ipw_norm[d$college == 0] <- d$ipw_trimmed[d$college == 0] /
  sum(d$ipw_trimmed[d$college == 0]) * sum(d$college == 0)

cat("\nWeight summary (normalised, trimmed):\n")
cat("  Treated: "); print(summary(d$ipw_norm[d$college == 1]))
cat("  Control: "); print(summary(d$ipw_norm[d$college == 0]))

# â”€â”€ 5. Doubly-robust estimation: IPW + outcome regression â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Weighted OLS with covariates provides doubly-robust protection
fmla_out <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))
fit <- lm(fmla_out, data = d, weights = ipw_norm)

# Use HC2 robust SEs (Hajek-style IPW)
library(lmtest)
library(sandwich)
coef_test <- coeftest(fit, vcov. = vcovHC(fit, type = "HC2"))

ate <- coef_test["college", "Estimate"]
se  <- coef_test["college", "Std. Error"]
ci_lo <- ate - 1.96 * se
ci_hi <- ate + 1.96 * se

cat("\nâ•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•\n")
cat(sprintf("ATE of college on political participation: %.4f\n", ate))
cat(sprintf("95%% CI: [%.4f, %.4f]\n", ci_lo, ci_hi))
cat(sprintf("SE: %.4f\n", se))
cat("â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•\n")

# â”€â”€ 6. Write results to CSV â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(run = 9, estimate = ate, ci_lower = ci_lo, ci_upper = ci_hi)
outfile <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
write.csv(out, outfile, row.names = FALSE)

cat(sprintf("\nResults written to %s\n", outfile))
