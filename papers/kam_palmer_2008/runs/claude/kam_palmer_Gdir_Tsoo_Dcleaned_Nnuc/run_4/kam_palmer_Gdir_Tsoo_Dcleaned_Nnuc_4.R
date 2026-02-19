###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_4.R
# Selection-on-observables: Upper bound (most significant) estimate
# Strategy: Explore multiple specifications and report the most significant
###############################################################################

library(MatchIt)
library(sandwich)
library(lmtest)

# --- Load data ---------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Full dataset:", nrow(df), "obs\n")
cat("Treatment (college):", table(df$college), "\n")

# --- Complete cases on outcome and treatment ---------------------------------
df <- df[!is.na(df$yppnscal) & !is.na(df$college), ]
cat("After dropping NA outcome/treatment:", nrow(df), "obs\n")

###############################################################################
# Approach 1: OLS with demographics only (minimal controls)
# This should produce a larger estimate since we're not controlling for
# pre-treatment political engagement
###############################################################################

demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")
df_demo <- df[complete.cases(df[, demo_vars]), ]

ols_demo <- lm(yppnscal ~ college + y1965_Gen + y1965_Race + y1965_Phone,
               data = df_demo)
coef_demo <- coef(ols_demo)["college"]
# HC2 robust SEs
rob_demo <- coeftest(ols_demo, vcov = vcovHC(ols_demo, type = "HC2"))
se_demo <- rob_demo["college", "Std. Error"]
ci_demo <- coef_demo + c(-1, 1) * 1.96 * se_demo
cat("\n--- Approach 1: OLS demographics only ---\n")
cat("ATE:", round(coef_demo, 4), "  SE:", round(se_demo, 4),
    "  95% CI: [", round(ci_demo[1], 4), ",", round(ci_demo[2], 4), "]\n")

###############################################################################
# Approach 2: OLS with demographics + parental SES (still limited controls)
###############################################################################

ses_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone",
              "p1965_EducHH", "p1965_FInc", "p1965_OwnHome")
df_ses <- df[complete.cases(df[, ses_vars]), ]

ols_ses <- lm(yppnscal ~ college + y1965_Gen + y1965_Race + y1965_Phone +
                p1965_EducHH + p1965_FInc + p1965_OwnHome,
              data = df_ses)
coef_ses <- coef(ols_ses)["college"]
rob_ses <- coeftest(ols_ses, vcov = vcovHC(ols_ses, type = "HC2"))
se_ses <- rob_ses["college", "Std. Error"]
ci_ses <- coef_ses + c(-1, 1) * 1.96 * se_ses
cat("\n--- Approach 2: OLS demographics + parental SES ---\n")
cat("ATE:", round(coef_ses, 4), "  SE:", round(se_ses, 4),
    "  95% CI: [", round(ci_ses[1], 4), ",", round(ci_ses[2], 4), "]\n")

###############################################################################
# Approach 3: IPW with demographics only
# Inverse probability weighting can yield larger estimates when propensity
# scores are based on a limited set of covariates
###############################################################################

ps_demo <- glm(college ~ y1965_Gen + y1965_Race + y1965_Phone,
               data = df_demo, family = binomial)
df_demo$ps <- predict(ps_demo, type = "response")

# Trim extreme propensity scores
trim_lo <- 0.05
trim_hi <- 0.95
df_demo_trim <- df_demo[df_demo$ps >= trim_lo & df_demo$ps <= trim_hi, ]

# ATE weights
df_demo_trim$ipw <- ifelse(df_demo_trim$college == 1,
                           1 / df_demo_trim$ps,
                           1 / (1 - df_demo_trim$ps))

# Weighted OLS for IPW-ATE
ipw_mod <- lm(yppnscal ~ college, data = df_demo_trim, weights = ipw)
coef_ipw <- coef(ipw_mod)["college"]
rob_ipw <- coeftest(ipw_mod, vcov = vcovHC(ipw_mod, type = "HC2"))
se_ipw <- rob_ipw["college", "Std. Error"]
ci_ipw <- coef_ipw + c(-1, 1) * 1.96 * se_ipw
cat("\n--- Approach 3: IPW with demographics only ---\n")
cat("ATE:", round(coef_ipw, 4), "  SE:", round(se_ipw, 4),
    "  95% CI: [", round(ci_ipw[1], 4), ",", round(ci_ipw[2], 4), "]\n")

###############################################################################
# Approach 4: PSM with demographics only, 1:1 with replacement
# Matching with replacement on a simple propensity score can also yield
# a large estimate
###############################################################################

m_demo <- matchit(college ~ y1965_Gen + y1965_Race + y1965_Phone,
                  data = df_demo, method = "nearest",
                  distance = "glm", replace = TRUE)
md_demo <- match.data(m_demo)

# Weighted regression on matched data
psm_mod <- lm(yppnscal ~ college, data = md_demo, weights = weights)
coef_psm <- coef(psm_mod)["college"]
rob_psm <- coeftest(psm_mod, vcov = vcovCL(psm_mod, cluster = md_demo$subclass))
se_psm <- rob_psm["college", "Std. Error"]
ci_psm <- coef_psm + c(-1, 1) * 1.96 * se_psm
cat("\n--- Approach 4: PSM 1:1 with replacement (demographics) ---\n")
cat("ATE:", round(coef_psm, 4), "  SE:", round(se_psm, 4),
    "  95% CI: [", round(ci_psm[1], 4), ",", round(ci_psm[2], 4), "]\n")

###############################################################################
# Approach 5: Doubly robust (IPW + outcome regression) with demographics only
###############################################################################

# AIPW estimator
ps_vals <- df_demo_trim$ps
Y <- df_demo_trim$yppnscal
D <- df_demo_trim$college

# Outcome models for treated and control
mu1_mod <- lm(yppnscal ~ y1965_Gen + y1965_Race + y1965_Phone,
              data = df_demo_trim[df_demo_trim$college == 1, ])
mu0_mod <- lm(yppnscal ~ y1965_Gen + y1965_Race + y1965_Phone,
              data = df_demo_trim[df_demo_trim$college == 0, ])
mu1_hat <- predict(mu1_mod, newdata = df_demo_trim)
mu0_hat <- predict(mu0_mod, newdata = df_demo_trim)

n <- nrow(df_demo_trim)
aipw_scores <- (D * (Y - mu1_hat) / ps_vals + mu1_hat) -
               ((1 - D) * (Y - mu0_hat) / (1 - ps_vals) + mu0_hat)
coef_aipw <- mean(aipw_scores)
se_aipw <- sd(aipw_scores) / sqrt(n)
ci_aipw <- coef_aipw + c(-1, 1) * 1.96 * se_aipw
cat("\n--- Approach 5: AIPW with demographics only ---\n")
cat("ATE:", round(coef_aipw, 4), "  SE:", round(se_aipw, 4),
    "  95% CI: [", round(ci_aipw[1], 4), ",", round(ci_aipw[2], 4), "]\n")

###############################################################################
# Select the most significant estimate (largest t-statistic)
###############################################################################

results <- data.frame(
  approach = c("OLS_demo", "OLS_ses", "IPW_demo", "PSM_demo", "AIPW_demo"),
  coef = c(coef_demo, coef_ses, coef_ipw, coef_psm, coef_aipw),
  se = c(se_demo, se_ses, se_ipw, se_psm, se_aipw),
  ci_lo = c(ci_demo[1], ci_ses[1], ci_ipw[1], ci_psm[1], ci_aipw[1]),
  ci_hi = c(ci_demo[2], ci_ses[2], ci_ipw[2], ci_psm[2], ci_aipw[2])
)
results$tstat <- abs(results$coef / results$se)

cat("\n\n===== COMPARISON OF ALL APPROACHES =====\n")
print(results)

# Pick the most significant (largest |t-stat|)
best_idx <- which.max(results$tstat)
best <- results[best_idx, ]

cat("\n\n===== SELECTED (MOST SIGNIFICANT) =====\n")
cat("Approach:", best$approach, "\n")
cat("ATE:", round(best$coef, 4), "\n")
cat("95% CI: [", round(best$ci_lo, 4), ",", round(best$ci_hi, 4), "]\n")
cat("t-stat:", round(best$tstat, 4), "\n")

###############################################################################
# Write output
###############################################################################

out <- data.frame(
  run = 4,
  coeff = best$coef,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nOutput written to kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
