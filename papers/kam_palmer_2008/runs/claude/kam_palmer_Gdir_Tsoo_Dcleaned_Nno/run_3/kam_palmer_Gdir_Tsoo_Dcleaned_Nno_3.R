# Selection on Observables: Effect of College on Political Participation
# Run 3: OLS with full covariate adjustment

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw data dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- Identify treatment, outcome, and covariates ----
treatment <- "college"
outcome <- "yppnscal"

# All pre-treatment covariates (y1965_* and p1965_* variables)
# Exclude identifiers, treatment, outcome, and placebo variables
exclude_vars <- c("interviewid", treatment, outcome,
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)

cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing data ----
# Check missingness
missing_pct <- colMeans(is.na(df[, c(treatment, outcome, covariates)]))
cat("\nVariables with missing data:\n")
print(missing_pct[missing_pct > 0])

# Drop observations missing treatment or outcome
df <- df[!is.na(df[[treatment]]) & !is.na(df[[outcome]]), ]
cat("\nAfter dropping missing treatment/outcome:", nrow(df), "observations\n")

# For covariates: impute missing values with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    # Create missingness indicator
    df[[paste0(v, "_miss")]] <- as.integer(is.na(df[[v]]))
    # Impute with median
    med_val <- median(df[[v]], na.rm = TRUE)
    df[[v]][is.na(df[[v]])] <- med_val
  }
}

# Update covariate list to include missingness indicators
covariates_full <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
# Remove placebo variables
covariates_full <- covariates_full[!covariates_full %in%
  c("p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")]

cat("Total covariates (including miss indicators):", length(covariates_full), "\n")

# ---- Identify categorical variables that need factor treatment ----
# Variables with few unique values that look categorical
# Check unique value counts
for (v in covariates_full) {
  n_unique <- length(unique(df[[v]]))
  if (n_unique <= 7 & n_unique > 2) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# ---- Approach: OLS with full covariate adjustment ----
# Build formula
formula_str <- paste0(outcome, " ~ ", treatment, " + ",
                       paste(covariates_full, collapse = " + "))
formula_obj <- as.formula(formula_str)

# Fit OLS
ols_fit <- lm(formula_obj, data = df)

# Extract treatment effect
coef_est <- coef(ols_fit)[[treatment]]
se_est <- summary(ols_fit)$coefficients[treatment, "Std. Error"]

# 95% confidence interval
ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est

cat("\n=== Results: OLS with Full Covariate Adjustment ===\n")
cat("ATE estimate:", round(coef_est, 4), "\n")
cat("Std. Error:", round(se_est, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# ---- Write results to CSV ----
out_row <- data.frame(
  run = 3,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"

# Append if file exists, otherwise create with header
if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
