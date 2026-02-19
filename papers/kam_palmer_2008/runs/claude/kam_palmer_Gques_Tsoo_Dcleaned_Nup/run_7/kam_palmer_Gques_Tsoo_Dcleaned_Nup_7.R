# ==============================================================================
# Selection-on-Observables Analysis: Effect of College on Political Participation
# Doubly Robust (AIPW) Estimation
# ==============================================================================

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Full dataset dimensions:", nrow(df), "x", ncol(df), "\n")
cat("Treatment (college) distribution:\n")
print(table(df$college, useNA = "ifany"))
cat("Outcome (yppnscal) summary:\n")
print(summary(df$yppnscal))

# --------------------------------------------------------------------------
# Identify covariates: all y1965_ and p1965_ variables (excluding placebo vars)
# --------------------------------------------------------------------------
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
# Remove placebo variables -- they are post-treatment or mechanical
covars <- covars[!grepl("Placebo", covars)]
cat("\nNumber of covariates:", length(covars), "\n")

# --------------------------------------------------------------------------
# Handle missing data
# --------------------------------------------------------------------------
# Keep only rows with non-missing treatment and outcome
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]
cat("After removing missing treatment/outcome:", nrow(df), "\n")

# Check missingness in covariates
miss_pct <- sapply(df[, covars], function(x) mean(is.na(x)))
cat("\nCovariate missingness summary:\n")
print(summary(miss_pct))

# Drop covariates with >20% missing
covars_keep <- names(miss_pct[miss_pct <= 0.20])
covars_drop <- names(miss_pct[miss_pct > 0.20])
if (length(covars_drop) > 0) {
  cat("Dropping covariates with >20% missing:", covars_drop, "\n")
}
covars <- covars_keep

# For remaining covariates, impute missing values with median and add missingness indicators
for (v in covars) {
  if (any(is.na(df[[v]]))) {
    df[[paste0(v, "_miss")]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
  }
}

# Update covariate list to include missingness indicators
miss_indicators <- grep("_miss$", names(df), value = TRUE)
covars_full <- c(covars, miss_indicators)
cat("Total covariates (including missingness indicators):", length(covars_full), "\n")

# --------------------------------------------------------------------------
# Identify categorical variables and convert to factors
# --------------------------------------------------------------------------
# Variables that are categorical based on the codebook
# (party ID, race, gender, employment, education, next school plans, etc.)
cat_vars <- c(
  "y1965_PID", "y1965_Gen", "y1965_Race", "y1965_NextSch",
  "p1965_PID", "p1965_Gen", "p1965_Race", "p1965_Employ"
)
cat_vars <- intersect(cat_vars, covars)

for (v in cat_vars) {
  df[[v]] <- as.factor(df[[v]])
}

# --------------------------------------------------------------------------
# Complete case analysis on the final covariate set
# --------------------------------------------------------------------------
analysis_vars <- c("yppnscal", "college", covars_full)
df_complete <- df[complete.cases(df[, analysis_vars]), ]
cat("Complete cases for analysis:", nrow(df_complete), "\n")
cat("Treated:", sum(df_complete$college == 1), " Control:", sum(df_complete$college == 0), "\n")

# --------------------------------------------------------------------------
# Doubly Robust (AIPW) Estimation
# --------------------------------------------------------------------------
# Step 1: Propensity score model (logistic regression)
ps_formula <- as.formula(paste("college ~", paste(covars_full, collapse = " + ")))
ps_model <- glm(ps_formula, data = df_complete, family = binomial(link = "logit"))
df_complete$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
print(summary(df_complete$pscore))

# Trim extreme propensity scores to improve finite-sample performance
trim_lo <- 0.02
trim_hi <- 0.98
df_trimmed <- df_complete[df_complete$pscore >= trim_lo & df_complete$pscore <= trim_hi, ]
cat("After trimming propensity scores [", trim_lo, ",", trim_hi, "]:", nrow(df_trimmed), "obs\n")
cat("Treated:", sum(df_trimmed$college == 1), " Control:", sum(df_trimmed$college == 0), "\n")

# Step 2: Outcome models (OLS for each treatment arm)
out_formula <- as.formula(paste("yppnscal ~", paste(covars_full, collapse = " + ")))

out_model_1 <- lm(out_formula, data = df_trimmed[df_trimmed$college == 1, ])
out_model_0 <- lm(out_formula, data = df_trimmed[df_trimmed$college == 0, ])

# Predicted potential outcomes for all units
df_trimmed$mu1 <- predict(out_model_1, newdata = df_trimmed)
df_trimmed$mu0 <- predict(out_model_0, newdata = df_trimmed)

# Step 3: AIPW estimator
n <- nrow(df_trimmed)
A <- df_trimmed$college
Y <- df_trimmed$yppnscal
e <- df_trimmed$pscore
mu1 <- df_trimmed$mu1
mu0 <- df_trimmed$mu0

# AIPW influence function for ATE
phi1 <- mu1 + A * (Y - mu1) / e
phi0 <- mu0 + (1 - A) * (Y - mu0) / (1 - e)
tau_i <- phi1 - phi0

ate <- mean(tau_i)
se_ate <- sd(tau_i) / sqrt(n)

cat("\n=== AIPW Results ===\n")
cat("ATE:", round(ate, 4), "\n")
cat("SE:", round(se_ate, 4), "\n")

# 95% confidence interval (based on influence function CLT)
ci_lo <- ate - qnorm(0.975) * se_ate
ci_hi <- ate + qnorm(0.975) * se_ate
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# --------------------------------------------------------------------------
# Write results
# --------------------------------------------------------------------------
results <- data.frame(
  run = 7,
  coeff = ate,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

write.csv(results, "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv", row.names = FALSE)

cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv\n")
cat("Done.\n")
