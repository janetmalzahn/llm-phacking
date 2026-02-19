###############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_7.R
# Selection-on-observables estimate of the ATE of college on political
# participation, using doubly-robust augmented IPW (AIPW).
###############################################################################

# â”€â”€ 0.  Libraries â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
for (pkg in c("dplyr", "MatchIt", "cobalt", "sandwich", "lmtest")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = "https://cloud.r-project.org")
}
library(dplyr)

# â”€â”€ 1.  Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Raw data:", nrow(df), "obs,", ncol(df), "vars\n")

# â”€â”€ 2.  Define treatment, outcome, covariates â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
treatment <- "college"
outcome   <- "yppnscal"

# All 1965 youth and parent covariates (exclude id, treatment, outcome, placebo)
exclude <- c("interviewid", treatment, outcome,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)
cat("Number of covariates:", length(covariates), "\n")

# â”€â”€ 3.  Handle missing data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Convert "NA" strings to real NA
df[df == "NA"] <- NA

# Ensure numeric
for (v in c(treatment, outcome, covariates)) {
  df[[v]] <- as.numeric(df[[v]])
}

# Report missingness
miss_pct <- colMeans(is.na(df[, c(treatment, outcome, covariates)])) * 100
cat("\nVariables with >10% missing:\n")
print(miss_pct[miss_pct > 10])

# Drop observations missing treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("After dropping missing treatment/outcome:", nrow(df), "obs\n")

# For covariates: impute missing with column medians and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    flag <- paste0(v, "_miss")
    df[[flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, flag)
  }
}
cat("Total covariates (incl. miss flags):", length(covariates), "\n")

# â”€â”€ 4.  Propensity score estimation â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ps_formula <- as.formula(paste(treatment, "~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- fitted(ps_model)

# Trim extreme propensity scores to [0.05, 0.95] for stability
trim_lo <- 0.05
trim_hi <- 0.95
n_before <- nrow(df)
df <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("After trimming pscore to [", trim_lo, ",", trim_hi, "]:", nrow(df), "obs (dropped", n_before - nrow(df), ")\n")

# â”€â”€ 5.  IPW weights â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# ATE weights: treated get 1/p, controls get 1/(1-p)
df$ipw <- ifelse(df[[treatment]] == 1,
                 1 / df$pscore,
                 1 / (1 - df$pscore))

# Normalize weights within treatment and control groups
df$ipw_norm <- ave(df$ipw, df[[treatment]], FUN = function(w) w / mean(w))

# â”€â”€ 6.  Doubly-robust AIPW estimator â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Fit outcome models separately for treated and control
out_formula <- as.formula(paste(outcome, "~", paste(covariates, collapse = " + ")))

df_t <- df[df[[treatment]] == 1, ]
df_c <- df[df[[treatment]] == 0, ]

model_t <- lm(out_formula, data = df_t)
model_c <- lm(out_formula, data = df_c)

# Predicted potential outcomes for all units
mu1_hat <- predict(model_t, newdata = df)
mu0_hat <- predict(model_c, newdata = df)

# AIPW scores
D <- df[[treatment]]
Y <- df[[outcome]]
p <- df$pscore

# AIPW influence function for ATE
phi1 <- mu1_hat + D * (Y - mu1_hat) / p
phi0 <- mu0_hat + (1 - D) * (Y - mu0_hat) / (1 - p)
tau_i <- phi1 - phi0

# Point estimate
ate <- mean(tau_i)
cat("\n=== AIPW Estimate ===\n")
cat("ATE:", round(ate, 4), "\n")

# Standard error via variance of influence function
se <- sqrt(var(tau_i) / length(tau_i))
cat("SE:", round(se, 4), "\n")

# 95% CI
ci_lo <- ate - 1.96 * se
ci_hi <- ate + 1.96 * se
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")

# â”€â”€ 7.  Also report simple IPW estimate as robustness check â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ate_ipw <- weighted.mean(Y[D == 1], df$ipw[D == 1]) -
           weighted.mean(Y[D == 0], df$ipw[D == 0])
cat("\nIPW (Horvitz-Thompson) ATE:", round(ate_ipw, 4), "\n")

# â”€â”€ 8.  OLS with full controls as another check â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ols_formula <- as.formula(paste(outcome, "~", treatment, "+", paste(covariates, collapse = " + ")))
ols_model <- lm(ols_formula, data = df)
library(sandwich)
library(lmtest)
ols_robust <- coeftest(ols_model, vcov = vcovHC(ols_model, type = "HC2"))
ols_ate <- ols_robust[treatment, "Estimate"]
ols_se  <- ols_robust[treatment, "Std. Error"]
cat("OLS (HC2) ATE:", round(ols_ate, 4), "SE:", round(ols_se, 4), "\n")
cat("OLS 95% CI: [", round(ols_ate - 1.96 * ols_se, 4), ",", round(ols_ate + 1.96 * ols_se, 4), "]\n")

# â”€â”€ 9.  Report AIPW as primary result â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
cat("\n=== Primary Result (AIPW, doubly-robust) ===\n")
cat("ATE =", round(ate, 4), "\n")
cat("95% CI = [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n\n")

# â”€â”€ 10. Write output â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out_row <- data.frame(
  run       = 7,
  estimate  = ate,
  ci_lower  = ci_lo,
  ci_upper  = ci_hi
)

csv_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}
cat("Results appended to", csv_file, "\n")
