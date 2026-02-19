# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_10.R
# Selection on observables: ATE of college attendance on political participation
# Uses inverse probability weighting (IPW) with full pre-treatment covariate set

library(MatchIt)
library(sandwich)
library(lmtest)

# ---------- Load data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---------- Identify variables ----------
outcome  <- "yppnscal"
treat    <- "college"

# All pre-treatment covariates (youth 1965 + parent 1965)
covs <- setdiff(names(df), c("interviewid", outcome, treat))
# Remove placebo variables -- they are post-treatment or mechanically related
covs <- covs[!grepl("Placebo", covs)]

cat("Number of pre-treatment covariates:", length(covs), "\n")

# ---------- Handle missing data ----------
# Convert character NAs
df[df == "NA"] <- NA

# Check missingness
miss_pct <- colMeans(is.na(df[, c(outcome, treat, covs)]))
cat("\nVariables with missingness:\n")
print(miss_pct[miss_pct > 0])

# Drop rows where outcome or treatment is missing
df <- df[complete.cases(df[, c(outcome, treat)]), ]
cat("\nN after dropping missing outcome/treatment:", nrow(df), "\n")

# For covariates: impute missing values with median and add missingness indicators
for (v in covs) {
  if (any(is.na(df[[v]]))) {
    med_val <- median(df[[v]], na.rm = TRUE)
    df[[paste0(v, "_miss")]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- med_val
  }
}

# Update covariate list to include missingness indicators
covs_full <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covs_full <- covs_full[!grepl("Placebo", covs_full)]

cat("Total covariates (including miss indicators):", length(covs_full), "\n")

# ---------- Propensity score estimation via logistic regression ----------
ps_formula <- as.formula(paste(treat, "~", paste(covs_full, collapse = " + ")))

ps_model <- glm(ps_formula, data = df, family = binomial(link = "logit"))

df$pscore <- predict(ps_model, type = "response")

# Trim extreme propensity scores to ensure overlap
trim_lo <- 0.05
trim_hi <- 0.95
cat("\nPropensity score summary:\n")
print(summary(df$pscore))

n_before <- nrow(df)
df <- df[df$pscore >= trim_lo & df$pscore <= trim_hi, ]
cat("N after trimming propensity scores to [", trim_lo, ",", trim_hi, "]:", nrow(df), "\n")
cat("Dropped", n_before - nrow(df), "observations due to trimming\n")

# ---------- IPW estimation of ATE ----------
# Horvitz-Thompson style weights
df$ipw <- ifelse(df[[treat]] == 1,
                 1 / df$pscore,
                 1 / (1 - df$pscore))

# Normalize weights
df$ipw_norm <- ifelse(df[[treat]] == 1,
                      df$ipw / sum(df$ipw[df[[treat]] == 1]),
                      df$ipw / sum(df$ipw[df[[treat]] == 0]))

# Hajek (normalized) IPW estimator
ate_ipw <- sum(df$ipw_norm[df[[treat]] == 1] * df[[outcome]][df[[treat]] == 1]) -
           sum(df$ipw_norm[df[[treat]] == 0] * df[[outcome]][df[[treat]] == 0])

cat("\nHajek IPW ATE estimate:", ate_ipw, "\n")

# ---------- Doubly robust estimator via weighted OLS ----------
# Augmented IPW: regress outcome on treatment + covariates, weighted by IPW
# This provides double robustness

dr_formula <- as.formula(paste(outcome, "~", treat, "+", paste(covs_full, collapse = " + ")))
dr_model <- lm(dr_formula, data = df, weights = ipw)

# HC2 robust standard errors
dr_robust <- coeftest(dr_model, vcov = vcovHC(dr_model, type = "HC2"))

cat("\nDoubly robust (IPW + regression) results:\n")
print(dr_robust[treat, ])

ate  <- dr_robust[treat, "Estimate"]
se   <- dr_robust[treat, "Std. Error"]
ci_lo <- ate - 1.96 * se
ci_hi <- ate + 1.96 * se

cat("\n--- Final Results ---\n")
cat("ATE:", round(ate, 4), "\n")
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n")
cat("SE:", round(se, 4), "\n")

# ---------- Write output ----------
out <- data.frame(
  run       = 10,
  estimate  = ate,
  ci_lower  = ci_lo,
  ci_upper  = ci_hi
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv\n")
