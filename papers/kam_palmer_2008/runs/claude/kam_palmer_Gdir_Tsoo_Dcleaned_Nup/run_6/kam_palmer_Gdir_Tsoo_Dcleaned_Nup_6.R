###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_6.R
# Selection on observables: ATE of college on political participation
# Method: Augmented Inverse Probability Weighting (AIPW / doubly robust)
###############################################################################

# --- Load data ---------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# --- Identify treatment, outcome, covariates --------------------------------
treatment <- "college"
outcome   <- "yppnscal"

# All pre-treatment covariates (youth 1965 and parent 1965 variables)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude <- c("interviewid", treatment, outcome,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

cat("Number of covariates:", length(covariates), "\n")

# --- Handle missing data -----------------------------------------------------
# Drop rows missing on treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("After dropping missing treatment/outcome:", nrow(df), "\n")

# For covariates: impute missing values with column medians and add missingness
# indicators (recommended for selection-on-observables to preserve sample size)
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    # Create missing indicator
    df[[paste0(v, "_miss")]] <- as.integer(is.na(df[[v]]))
    # Impute with median
    med_val <- median(df[[v]], na.rm = TRUE)
    df[[v]][is.na(df[[v]])] <- med_val
  }
}

# Update covariate list to include missingness indicators
covariates_full <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covariates_full <- setdiff(covariates_full, c("p1965_GPHighSchoolPlacebo",
                                                "p1965_HHCollegePlacebo"))

cat("Total covariates (including missingness indicators):", length(covariates_full), "\n")
cat("Treatment group sizes: treated =", sum(df[[treatment]] == 1),
    ", control =", sum(df[[treatment]] == 0), "\n")

# --- Propensity score model --------------------------------------------------
ps_formula <- as.formula(paste(treatment, "~", paste(covariates_full, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))
ps <- fitted(ps_model)

# Check overlap
cat("Propensity score range: [", round(min(ps), 4), ",", round(max(ps), 4), "]\n")
cat("Propensity score range (treated):   [", round(min(ps[df[[treatment]]==1]), 4), ",",
    round(max(ps[df[[treatment]]==1]), 4), "]\n")
cat("Propensity score range (control):   [", round(min(ps[df[[treatment]]==0]), 4), ",",
    round(max(ps[df[[treatment]]==0]), 4), "]\n")

# Trim extreme propensity scores for stability
trim_lo <- 0.01
trim_hi <- 0.99
keep <- ps >= trim_lo & ps <= trim_hi
cat("Observations trimmed:", sum(!keep), "\n")
df_trim <- df[keep, ]
ps_trim <- ps[keep]

# --- Outcome models (for AIPW) -----------------------------------------------
# Separate outcome regressions for treated and control
outcome_formula <- as.formula(paste(outcome, "~", paste(covariates_full, collapse = " + ")))

# Outcome model among treated
out_model_1 <- lm(outcome_formula, data = df_trim[df_trim[[treatment]] == 1, ])
# Outcome model among control
out_model_0 <- lm(outcome_formula, data = df_trim[df_trim[[treatment]] == 0, ])

# Predicted potential outcomes for all units
mu1_hat <- predict(out_model_1, newdata = df_trim)
mu0_hat <- predict(out_model_0, newdata = df_trim)

# --- AIPW estimator ----------------------------------------------------------
n <- nrow(df_trim)
T_i <- df_trim[[treatment]]
Y_i <- df_trim[[outcome]]
e_i <- ps_trim

# AIPW influence function components
aipw_1 <- mu1_hat + T_i * (Y_i - mu1_hat) / e_i
aipw_0 <- mu0_hat + (1 - T_i) * (Y_i - mu0_hat) / (1 - e_i)

# Individual-level treatment effect estimates
tau_i <- aipw_1 - aipw_0

# ATE
ate <- mean(tau_i)

# Standard error (using influence function variance)
se_ate <- sqrt(var(tau_i) / n)

# 95% confidence interval
ci_lo <- ate - qnorm(0.975) * se_ate
ci_hi <- ate + qnorm(0.975) * se_ate

cat("\n===== RESULTS =====\n")
cat("Method: Augmented Inverse Probability Weighting (AIPW / Doubly Robust)\n")
cat("ATE of college on political participation (yppnscal):\n")
cat("  Estimate:", round(ate, 4), "\n")
cat("  SE:      ", round(se_ate, 4), "\n")
cat("  95% CI:  [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")
cat("  N:       ", n, "\n")

# --- Write output ------------------------------------------------------------
out_row <- data.frame(
  run = 6,
  estimate = ate,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

write.csv(out_row, "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv",
          row.names = FALSE)

cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv\n")
