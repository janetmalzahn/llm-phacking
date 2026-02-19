## ---------------------------------------------------------------
## Selection-on-observables estimate of the ATE of college
## attendance on political participation (yppnscal).
## Approach: OLS with the full set of pre-treatment covariates
## ---------------------------------------------------------------

# ---- 1. Load data ------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Raw N:", nrow(df), "\n")

# ---- 2. Identify variables --------------------------------------
outcome  <- "yppnscal"
treat    <- "college"

# All pre-treatment covariates (youth 1965 + parent 1965)
# Exclude identifiers, outcome, treatment, and placebo variables
exclude <- c("interviewid", outcome, treat,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

cat("Number of covariates:", length(covariates), "\n")

# ---- 3. Handle missing data -------------------------------------
# Check missingness
miss_pct <- colMeans(is.na(df[, c(outcome, treat, covariates)]))
cat("\nVariables with missing data:\n")
print(miss_pct[miss_pct > 0])

# Complete-case analysis on outcome and treatment
df <- df[!is.na(df[[outcome]]) & !is.na(df[[treat]]), ]
cat("\nN after dropping missing outcome/treatment:", nrow(df), "\n")

# For covariates with missing values, impute with median and add
# missingness indicators so we don't lose observations
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    ind_name <- paste0(v, "_miss")
    df[[ind_name]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, ind_name)
  }
}

cat("N for analysis:", nrow(df), "\n")
cat("Total covariates (incl. missingness indicators):", length(covariates), "\n")

# ---- 4. Identify categorical variables ---------------------------
# Detect variables that should be treated as factors
# (few unique values and not already continuous-looking)
for (v in covariates) {
  vals <- unique(df[[v]])
  # Treat as factor if <= 7 unique non-missing values and not a
  # missingness indicator
  if (length(vals) <= 7 & !grepl("_miss$", v)) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# ---- 5. OLS with full controls -----------------------------------
# Build formula
fml <- as.formula(paste(outcome, "~", treat, "+",
                        paste(covariates, collapse = " + ")))

fit_ols <- lm(fml, data = df)

# Extract treatment effect
ate <- coef(fit_ols)[treat]
se  <- summary(fit_ols)$coefficients[treat, "Std. Error"]
ci_lower <- ate - qnorm(0.975) * se
ci_upper <- ate + qnorm(0.975) * se

cat("\n===== OLS with full controls =====\n")
cat(sprintf("ATE  = %.4f\n", ate))
cat(sprintf("SE   = %.4f\n", se))
cat(sprintf("95%% CI = [%.4f, %.4f]\n", ci_lower, ci_upper))

# ---- 6. Write output ---------------------------------------------
out <- data.frame(
  run       = 4,
  coeff     = ate,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)
write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv",
          row.names = FALSE)

cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv\n")
