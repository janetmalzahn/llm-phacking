# kam_palmer_Gques_Tsoo_Dcleaned_Nsig_8.R
# Selection on observables: OLS with pre-treatment covariates
# Estimates the ATE of attending college on political participation

library(MatchIt)
library(lmtest)
library(sandwich)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---- Identify treatment, outcome, covariates ----
treatment <- "college"
outcome <- "yppnscal"

# Use all pre-treatment covariates (youth 1965 and parent 1965 variables)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude_vars <- c("interviewid", treatment, outcome,
                  "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)

cat("Number of covariates:", length(covariates), "\n")
cat("N total:", nrow(df), "\n")
cat("N treated:", sum(df[[treatment]], na.rm = TRUE), "\n")
cat("N control:", sum(df[[treatment]] == 0, na.rm = TRUE), "\n")

# ---- Handle missing data ----
# Drop rows with missing treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]

# For covariates with missing values, impute with median and add missingness indicator
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, miss_flag)
  }
}

cat("N after cleaning:", nrow(df), "\n")

# ---- OLS regression with full covariate adjustment ----
fml <- as.formula(paste(outcome, "~", treatment, "+", paste(covariates, collapse = " + ")))
ols_fit <- lm(fml, data = df)

# HC2 robust standard errors
robust_test <- coeftest(ols_fit, vcov = vcovHC(ols_fit, type = "HC2"))

ate <- robust_test[treatment, "Estimate"]
se <- robust_test[treatment, "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
pval <- robust_test[treatment, "Pr(>|t|)"]

cat("\n===== OLS with full covariate adjustment =====\n")
cat("ATE estimate:", ate, "\n")
cat("Robust SE:", se, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", pval, "\n")
cat("Significant at 5%:", pval < 0.05, "\n")

# ---- Write output ----
out <- data.frame(
  run = 8,
  estimate = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv\n")
