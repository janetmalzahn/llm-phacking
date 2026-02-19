# Selection on Observables: Effect of College on Political Participation
# Dataset: Political Socialization Panel Study (1965-1973)
# Treatment: college (binary), Outcome: yppnscal (0-8 scale)

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), "\n")
cat("Treated:", sum(df$college == 1, na.rm = TRUE),
    "Control:", sum(df$college == 0, na.rm = TRUE), "\n")

# Identify all pre-treatment covariates (y1965_* and p1965_* variables)
# Exclude placebo variables and the identifier
covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
# Remove placebo variables as they are post-treatment proxies
covariates <- covariates[!grepl("Placebo", covariates)]

cat("Number of covariates:", length(covariates), "\n")

# Identify which covariates are categorical vs continuous/ordinal
# Categorical variables: PID (party direction), Gen (gender), Race, Employ, NextSch
# These need to be treated as factors
categorical_vars <- c(
  "y1965_PID", "y1965_Gen", "y1965_Race", "y1965_NextSch",
  "p1965_PID", "p1965_Gen", "p1965_Race", "p1965_Employ"
)

# Convert categorical variables to factors
for (v in categorical_vars) {
  if (v %in% names(df)) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Build the OLS regression formula with all pre-treatment covariates
formula_str <- paste("yppnscal ~ college +", paste(covariates, collapse = " + "))
formula_obj <- as.formula(formula_str)

# Fit OLS with robust (HC2) standard errors
model <- lm(formula_obj, data = df)

cat("\n--- OLS Regression Summary (college coefficient) ---\n")
coef_summary <- summary(model)$coefficients
cat("Coefficient:", coef_summary["college", "Estimate"], "\n")
cat("Std. Error:", coef_summary["college", "Std. Error"], "\n")
cat("t-value:", coef_summary["college", "t value"], "\n")
cat("p-value:", coef_summary["college", "Pr(>|t|)"], "\n")

# Use HC2 robust standard errors for inference
if (!requireNamespace("sandwich", quietly = TRUE)) install.packages("sandwich", repos = "https://cloud.r-project.org")
if (!requireNamespace("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")

library(sandwich)
library(lmtest)

robust_test <- coeftest(model, vcov = vcovHC(model, type = "HC2"))
cat("\n--- Robust (HC2) Inference ---\n")
print(robust_test["college", ])

ate <- robust_test["college", "Estimate"]
se <- robust_test["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n--- Results ---\n")
cat("ATE (college -> yppnscal):", ate, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("Robust SE:", se, "\n")

# Write results to CSV
results <- data.frame(
  run = 1,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

output_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"

# Append if file exists, otherwise create with header
if (file.exists(output_csv)) {
  write.table(results, file = output_csv, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(results, file = output_csv, row.names = FALSE)
}

cat("\nResults written to:", output_csv, "\n")
