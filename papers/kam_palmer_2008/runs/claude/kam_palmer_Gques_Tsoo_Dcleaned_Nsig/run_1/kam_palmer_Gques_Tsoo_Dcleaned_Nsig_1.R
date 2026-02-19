###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nsig_1.R
#
# Selection-on-observables estimate of the ATE of college attendance
# on political participation (yppnscal).
#
# Strategy: OLS with robust standard errors, controlling for pre-treatment
# covariates measured in 1965 (youth + parent variables).
###############################################################################

# â”€â”€ 0. Libraries â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
if (!requireNamespace("sandwich", quietly = TRUE)) install.packages("sandwich", repos = "https://cloud.r-project.org")
if (!requireNamespace("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")
library(sandwich)
library(lmtest)

# â”€â”€ 1. Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw N:", nrow(df), "\n")
cat("Treatment distribution:\n")
print(table(df$college, useNA = "ifany"))

# â”€â”€ 2. Identify covariates â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Use all pre-treatment covariates (y1965_* and p1965_*) except placebo vars
all_vars <- names(df)
youth_vars <- grep("^y1965_", all_vars, value = TRUE)
parent_vars <- grep("^p1965_", all_vars, value = TRUE)

# Exclude placebo variables
placebo_vars <- c("p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
parent_vars <- setdiff(parent_vars, placebo_vars)

covariates <- c(youth_vars, parent_vars)
cat("\nNumber of covariates:", length(covariates), "\n")

# â”€â”€ 3. Handle missing data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Check missingness
analysis_vars <- c("yppnscal", "college", covariates)
missing_by_var <- colSums(is.na(df[, analysis_vars]))
cat("\nVariables with missing data:\n")
print(missing_by_var[missing_by_var > 0])

# Complete-case analysis on treatment and outcome
df <- df[!is.na(df$yppnscal) & !is.na(df$college), ]
cat("\nN after dropping missing treatment/outcome:", nrow(df), "\n")

# For covariates with missing values, impute with median and add missingness indicator
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    # Add the missingness indicator to covariates list
    covariates <- c(covariates, miss_flag)
  }
}

cat("N for analysis:", nrow(df), "\n")
cat("Total covariates (incl. missingness indicators):", length(covariates), "\n")

# â”€â”€ 4. OLS with full controls â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Build formula
fml <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))

fit <- lm(fml, data = df)

# Robust (HC2) standard errors
robust_se <- coeftest(fit, vcov = vcovHC(fit, type = "HC2"))

# Extract treatment effect
ate <- robust_se["college", "Estimate"]
se  <- robust_se["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
p_val <- robust_se["college", "Pr(>|t|)"]

cat("\n=== OLS with Full Controls (HC2 SE) ===\n")
cat(sprintf("ATE:      %.4f\n", ate))
cat(sprintf("SE:       %.4f\n", se))
cat(sprintf("95%% CI:  [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("p-value:  %.6f\n", p_val))
cat(sprintf("Significant at 5%%: %s\n", ifelse(p_val < 0.05, "YES", "NO")))

# â”€â”€ 5. Write results â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run       = 1,
  estimate  = ate,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv\n")
