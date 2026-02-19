## kam_palmer_Gdir_Tsoo_Dcleaned_Nno_2.R
## Selection-on-observables: OLS with full pre-treatment covariates
## Estimates ATE of college attendance on political participation

# ---------- 1. Load data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---------- 2. Identify variables ----------
outcome  <- "yppnscal"
treat    <- "college"

# All pre-treatment covariates (youth 1965 + parent 1965), excluding IDs,
# outcome, treatment, and placebo variables
exclude <- c("interviewid", outcome, treat,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

# ---------- 3. Handle missingness ----------
# Convert any character NAs
df[df == "NA" | df == ""] <- NA

# For covariates, impute missing values with column medians and add
# missingness indicators where there is meaningful missingness
for (v in covariates) {
  df[[v]] <- as.numeric(df[[v]])
  if (any(is.na(df[[v]]))) {
    n_miss <- sum(is.na(df[[v]]))
    if (n_miss > 0) {
      # Add missing indicator
      df[[paste0(v, "_miss")]] <- as.integer(is.na(df[[v]]))
      # Impute with median
      med_val <- median(df[[v]], na.rm = TRUE)
      df[[v]][is.na(df[[v]])] <- med_val
    }
  }
}

# Drop rows with missing outcome or treatment
df <- df[complete.cases(df[, c(outcome, treat)]), ]

# Update covariate list to include missingness indicators
covariates_full <- setdiff(names(df), c("interviewid", outcome, treat,
                                         "p1965_GPHighSchoolPlacebo",
                                         "p1965_HHCollegePlacebo"))

# ---------- 4. Factor encoding for categorical variables ----------
# Identify categorical variables (variables with few unique values that
# are not binary). We treat variables with 3-7 unique values as categorical.
for (v in covariates_full) {
  unique_vals <- length(unique(df[[v]]))
  if (unique_vals >= 3 && unique_vals <= 7 && !grepl("_miss$", v)) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# ---------- 5. OLS regression with all covariates ----------
fml <- as.formula(paste(outcome, "~", treat, "+",
                        paste(covariates_full, collapse = " + ")))

fit <- lm(fml, data = df)

# Extract treatment coefficient and 95% CI
coef_est <- coef(fit)[treat]
ci <- confint(fit, parm = treat, level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("=== OLS with full covariates ===\n")
cat(sprintf("ATE estimate:  %.4f\n", coef_est))
cat(sprintf("95%% CI:       [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("N = %d\n", nobs(fit)))

# ---------- 6. Write results ----------
results <- data.frame(
  run       = 2,
  coeff     = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper,
  stringsAsFactors = FALSE
)

write.csv(results, "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv",
          row.names = FALSE)

cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv\n")
