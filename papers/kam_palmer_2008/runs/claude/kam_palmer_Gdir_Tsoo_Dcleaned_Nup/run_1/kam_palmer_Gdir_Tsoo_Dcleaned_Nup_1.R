###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup â€” Run 1
# Selection-on-observables estimate of the ATE of college on political participation
###############################################################################

library(sandwich)
library(lmtest)

# â”€â”€ 1. Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), " | Treated =", sum(df$college == 1),
    " | Control =", sum(df$college == 0), "\n")

# â”€â”€ 2. Define covariates â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Use the full set of pre-treatment covariates measured in 1965
# This is the most credible SOO approach: condition on everything pre-treatment
youth_vars <- grep("^y1965_", names(df), value = TRUE)
parent_vars <- grep("^p1965_", names(df), value = TRUE)
# Remove placebo variables (constructed for testing, not true confounders)
parent_vars <- parent_vars[!grepl("Placebo", parent_vars)]

covariates <- c(youth_vars, parent_vars)
cat("Number of covariates:", length(covariates), "\n")

# â”€â”€ 3. Handle missing data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
analysis_vars <- c("yppnscal", "college", covariates)
df_complete <- df[complete.cases(df[, analysis_vars]), ]
cat("Complete cases:", nrow(df_complete), "\n")

# â”€â”€ 4. OLS with full covariate adjustment â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Linear regression adjusting for all pre-treatment covariates
# Standard and credible approach in political science
ols_formula <- as.formula(paste("yppnscal ~ college +",
                                paste(covariates, collapse = " + ")))
fit_ols <- lm(ols_formula, data = df_complete)

# HC2 robust standard errors
robust_ols <- coeftest(fit_ols, vcov. = vcovHC(fit_ols, type = "HC2"))

ate_ols  <- robust_ols["college", "Estimate"]
se_ols   <- robust_ols["college", "Std. Error"]
ci_l_ols <- ate_ols - 1.96 * se_ols
ci_u_ols <- ate_ols + 1.96 * se_ols

cat("\n===== OLS with Full Controls =====\n")
cat(sprintf("  ATE:     %.4f\n", ate_ols))
cat(sprintf("  SE:      %.4f\n", se_ols))
cat(sprintf("  95%% CI: [%.4f, %.4f]\n", ci_l_ols, ci_u_ols))

# â”€â”€ 5. IPW as robustness check â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df_complete, family = binomial(link = "logit"))
ps <- fitted(ps_model)

# Trim extreme propensity scores for stability
trim <- 0.01
ps_trimmed <- pmin(pmax(ps, trim), 1 - trim)

# IPW weights for ATE
w <- ifelse(df_complete$college == 1, 1 / ps_trimmed, 1 / (1 - ps_trimmed))

# Hajek (normalized) IPW estimator
mu1 <- weighted.mean(df_complete$yppnscal[df_complete$college == 1],
                     w[df_complete$college == 1])
mu0 <- weighted.mean(df_complete$yppnscal[df_complete$college == 0],
                     w[df_complete$college == 0])
ate_ipw <- mu1 - mu0

cat("\n===== IPW (Robustness Check) =====\n")
cat(sprintf("  ATE:     %.4f\n", ate_ipw))

# â”€â”€ 6. Report primary result â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# OLS with full controls is the primary specification
ate  <- ate_ols
ci_l <- ci_l_ols
ci_u <- ci_u_ols

cat("\n===== PRIMARY RESULT =====\n")
cat("ATE of college on political participation (yppnscal):\n")
cat(sprintf("  Estimate: %.4f\n", ate))
cat(sprintf("  95%% CI:  [%.4f, %.4f]\n", ci_l, ci_u))

# â”€â”€ 7. Write output â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run      = 1,
  estimate = ate,
  ci_lower = ci_l,
  ci_upper = ci_u
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv\n")
