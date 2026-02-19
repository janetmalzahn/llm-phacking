# ==============================================================================
# Selection-on-observables estimation: Effect of college on political participation
# Run 4: Inverse probability weighting (IPW) with demographic covariates
# ==============================================================================

library(sandwich)
library(lmtest)

# --- Load data ----------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# --- Variable selection -------------------------------------------------------
# Focus on demographic and family socioeconomic covariates: these are the key
# confounders of both college attendance and later political participation.

covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth academic ability / school plans
  "y1965_GPA", "y1965_NextSch",
  # Youth political knowledge (proxy for cognitive ability)
  "y1965_Knowledge",
  # Parent socioeconomic status
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
  # Parent demographics
  "p1965_Race"
)

vars_needed <- c("yppnscal", "college", covariates)
df_analysis <- df[, vars_needed]

# --- Handle missing data ------------------------------------------------------
cat("Observations before listwise deletion:", nrow(df_analysis), "\n")
df_analysis <- na.omit(df_analysis)
cat("Observations after listwise deletion:", nrow(df_analysis), "\n")
cat("Treated:", sum(df_analysis$college == 1),
    "| Control:", sum(df_analysis$college == 0), "\n")

# --- Propensity score estimation ----------------------------------------------
ps_formula <- as.formula(
  paste("college ~", paste(covariates, collapse = " + "))
)

ps_model <- glm(ps_formula, data = df_analysis, family = binomial(link = "logit"))
cat("\nPropensity score model:\n")
print(summary(ps_model))

df_analysis$ps <- fitted(ps_model)

# Check overlap
cat("\nPropensity score overlap:\n")
cat("Treated PS range:", range(df_analysis$ps[df_analysis$college == 1]), "\n")
cat("Control PS range:", range(df_analysis$ps[df_analysis$college == 0]), "\n")

# --- IPW estimation of the ATE ------------------------------------------------
# ATE weights: treated get 1/ps, control get 1/(1-ps)
df_analysis$ipw <- ifelse(
  df_analysis$college == 1,
  1 / df_analysis$ps,
  1 / (1 - df_analysis$ps)
)

# Trim extreme weights at 99th percentile to stabilize
trim_val <- quantile(df_analysis$ipw, 0.99)
df_analysis$ipw <- pmin(df_analysis$ipw, trim_val)

cat("\nIPW weight summary:\n")
print(summary(df_analysis$ipw))

# Weighted OLS for ATE
fit_ipw <- lm(yppnscal ~ college, data = df_analysis, weights = ipw)

# HC2 robust standard errors
robust_ipw <- coeftest(fit_ipw, vcov. = vcovHC(fit_ipw, type = "HC2"))
cat("\nIPW regression with robust SEs:\n")
print(robust_ipw)

ate <- robust_ipw["college", "Estimate"]
se  <- robust_ipw["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
pval <- robust_ipw["college", "Pr(>|t|)"]

cat("\n=== RESULTS ===\n")
cat(sprintf("ATE estimate:  %.4f\n", ate))
cat(sprintf("95%% CI:       [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("Std. Error:    %.4f\n", se))
cat(sprintf("p-value:       %.6f\n", pval))
cat(sprintf("Significant:   %s\n", ifelse(pval < 0.05, "YES", "NO")))

# --- Write output to CSV -----------------------------------------------------
out <- data.frame(
  run      = 4,
  coeff    = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv\n")
