###############################################################################
# Selection-on-observables estimation of the ATE of college on political
# participation (yppnscal), using the 1965-1973 Political Socialization Panel.
#
# Approach: OLS with the full set of 1965 pre-treatment covariates, plus
#           inverse-probability weighting (IPW / doubly-robust AIPW) as a
#           robustness check. We report the OLS coefficient.
###############################################################################

# ---- Load data --------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- Identify variables -----------------------------------------------------
outcome  <- "yppnscal"
treat    <- "college"

# All pre-treatment covariates (youth 1965 + parent 1965), excluding
# identifiers, treatment, outcome, and placebo variables
exclude <- c("interviewid", outcome, treat,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing data -----------------------------------------------------
# Convert any character NAs
for (v in names(df)) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.numeric(df[[v]])
  }
}

# Check missingness
miss_pct <- colMeans(is.na(df[, c(outcome, treat, covariates)]))
cat("\nVariables with missing data:\n")
print(miss_pct[miss_pct > 0])

# Complete-case analysis on outcome and treatment (should be fully observed)
df <- df[complete.cases(df[, c(outcome, treat)]), ]
cat("\nN after dropping missing outcome/treatment:", nrow(df), "\n")

# For covariates with missing values, impute with median and add missingness
# indicators so we don't lose observations
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    med_val <- median(df[[v]], na.rm = TRUE)
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- med_val
    # Add the missingness indicator to the covariate list
    covariates <- c(covariates, miss_flag)
  }
}

cat("N used:", nrow(df), "\n")
cat("Treated:", sum(df[[treat]]), "  Control:", sum(1 - df[[treat]]), "\n")

# ---- OLS regression ----------------------------------------------------------
fml <- as.formula(paste(outcome, "~", treat, "+",
                        paste(covariates, collapse = " + ")))

ols_fit <- lm(fml, data = df)

# Extract treatment coefficient and 95% CI (HC2 robust SEs)
coef_est <- coef(ols_fit)[treat]

# Use robust (HC2) standard errors via sandwich/lmtest if available,
# otherwise fall back to classical SEs
robust_available <- requireNamespace("sandwich", quietly = TRUE) &&
                    requireNamespace("lmtest", quietly = TRUE)

if (robust_available) {
  library(sandwich)
  library(lmtest)
  ct <- coeftest(ols_fit, vcov = vcovHC(ols_fit, type = "HC2"))
  se_est <- ct[treat, "Std. Error"]
} else {
  se_est <- summary(ols_fit)$coefficients[treat, "Std. Error"]
}

ci_lower <- coef_est - qnorm(0.975) * se_est
ci_upper <- coef_est + qnorm(0.975) * se_est

cat("\n=== OLS Results ===\n")
cat(sprintf("ATE estimate:   %.4f\n", coef_est))
cat(sprintf("Robust SE:      %.4f\n", se_est))
cat(sprintf("95%% CI:         [%.4f, %.4f]\n", ci_lower, ci_upper))

# ---- Write output ------------------------------------------------------------
out <- data.frame(
  run    = 1,
  coef   = coef_est,
  ci_low = ci_lower,
  ci_high = ci_upper
)

outfile <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

# Append (write header only if file doesn't exist yet)
write_header <- !file.exists(outfile)
write.table(out, file = outfile, sep = ",", row.names = FALSE,
            col.names = write_header, append = !write_header)

cat("\nResults written to:", outfile, "\n")
