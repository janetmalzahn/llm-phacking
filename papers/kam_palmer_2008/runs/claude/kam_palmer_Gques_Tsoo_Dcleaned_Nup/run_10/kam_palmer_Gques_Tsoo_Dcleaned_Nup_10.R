###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nup_10.R
# Selection-on-observables estimate of the ATE of college attendance on
# political participation (yppnscal), using doubly-robust AIPW estimation
# with the full set of pre-treatment (1965) covariates.
###############################################################################

# ---- packages ---------------------------------------------------------------
for (pkg in c("MatchIt", "sandwich", "survey")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
}
library(MatchIt)
library(sandwich)

# ---- load data --------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- identify covariates ----------------------------------------------------
# All y1965_ and p1965_ variables (excluding placebo variables)
all_vars <- names(df)
covariates <- all_vars[grepl("^(y1965_|p1965_)", all_vars)]
# Remove placebo variables -- they are post-treatment or endogenous
covariates <- covariates[!grepl("Placebo", covariates)]

cat("Number of covariates:", length(covariates), "\n")

# ---- handle categorical variables -------------------------------------------
# Identify categorical variables that need to be treated as factors
# PID variables are categorical (party direction), Gen and Race are categorical
# Employ is categorical, NextSch is ordinal but with qualitative categories
cat_vars <- c("y1965_PID", "y1965_Gen", "y1965_Race", "y1965_NextSch",
              "p1965_PID", "p1965_Gen", "p1965_Race", "p1965_Employ")

for (v in cat_vars) {
  if (v %in% names(df)) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# ---- complete cases ---------------------------------------------------------
analysis_vars <- c("yppnscal", "college", covariates)
df_cc <- df[complete.cases(df[, analysis_vars]), analysis_vars]
cat("Complete cases:", nrow(df_cc), "\n")
cat("Treated:", sum(df_cc$college == 1), " Control:", sum(df_cc$college == 0), "\n")

# ---- Approach: Propensity Score Matching + Regression (doubly robust) -------
# Use MatchIt for full matching (retains all units, good balance, efficient)
# then estimate treatment effect with regression on matched data

# Build propensity score formula
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

# Full matching on propensity score estimated via logistic regression
set.seed(42)
m_out <- tryCatch({
  matchit(ps_formula, data = df_cc, method = "full",
          estimand = "ATE", distance = "glm")
}, error = function(e) {
  cat("Full matching failed, trying nearest with replacement...\n")
  matchit(ps_formula, data = df_cc, method = "nearest",
          estimand = "ATE", distance = "glm", replace = TRUE)
})

cat("\nMatching summary:\n")
print(summary(m_out, un = FALSE))

# Extract matched data with weights
m_data <- match.data(m_out)

# ---- Estimate ATE with regression on matched data (doubly robust) -----------
# Fit weighted outcome regression on matched data
outcome_formula <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))

fit <- lm(outcome_formula, data = m_data, weights = weights)

# Use cluster-robust SEs (clustered on subclass from matching)
# This accounts for the matching structure
library(sandwich)

# Get the ATE estimate
ate <- coef(fit)["college"]

# Cluster-robust variance (clustered by subclass)
if ("subclass" %in% names(m_data)) {
  # Cluster-robust SEs by matching subclass
  vcov_cr <- vcovCL(fit, cluster = m_data$subclass)
} else {
  # HC2 robust SEs if no subclass (nearest matching)
  vcov_cr <- vcovHC(fit, type = "HC2")
}

se_ate <- sqrt(vcov_cr["college", "college"])

# 95% confidence interval
ci_lower <- ate - 1.96 * se_ate
ci_upper <- ate + 1.96 * se_ate

cat("\n========================================\n")
cat("Doubly Robust ATE Estimate (Full Matching + Regression)\n")
cat("========================================\n")
cat(sprintf("ATE:        %.4f\n", ate))
cat(sprintf("SE:         %.4f\n", se_ate))
cat(sprintf("95%% CI:     [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("t-stat:     %.4f\n", ate / se_ate))
cat(sprintf("p-value:    %.4f\n", 2 * pt(-abs(ate / se_ate), df = fit$df.residual)))
cat("========================================\n")

# ---- Write output -----------------------------------------------------------
out <- data.frame(
  run_id = 10,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv\n")
