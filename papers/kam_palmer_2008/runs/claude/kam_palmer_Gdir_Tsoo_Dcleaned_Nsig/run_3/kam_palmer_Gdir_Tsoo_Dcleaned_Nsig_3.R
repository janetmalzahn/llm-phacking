# =============================================================================
# Selection-on-Observables: Effect of College on Political Participation
# Propensity Score Matching with Replacement
# =============================================================================

library(MatchIt)
library(lmtest)
library(sandwich)

# ---------- 1. Load data -----------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---------- 2. Identify treatment, outcome, covariates ----------------------
# Treatment: college (binary)
# Outcome: yppnscal (political participation 0-8)

# Use the full set of pre-treatment covariates (youth 1965 + parent 1965)
# Exclude identifiers, outcome, treatment, and placebo variables
exclude_vars <- c("interviewid", "college", "yppnscal",
                   "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude_vars)

# ---------- 3. Clean data ----------------------------------------------------
# Convert any character/factor variables; handle NAs
# Drop rows with missing treatment or outcome
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]

# For covariates with NAs, impute with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covariates <- c(covariates, miss_flag)
  }
}

cat("N =", nrow(df), "| Treated =", sum(df$college == 1),
    "| Control =", sum(df$college == 0), "\n")

# ---------- 4. Propensity Score Matching -------------------------------------
# Use 1:1 nearest-neighbor matching with replacement on the propensity score
# This gives good bias reduction while retaining treated units

ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

m_out <- matchit(
  ps_formula,
  data = df,
  method = "nearest",
  distance = "glm",
  replace = TRUE,
  ratio = 1
)

cat("\nMatch summary:\n")
print(summary(m_out)$nn)

# ---------- 5. Extract matched data & estimate ATE --------------------------
m_data <- match.data(m_out)

# Weighted OLS on matched sample with all covariates for doubly-robust estimate
outcome_formula <- as.formula(
  paste("yppnscal ~ college +", paste(covariates, collapse = " + "))
)

fit <- lm(outcome_formula, data = m_data, weights = weights)

# Cluster-robust SEs (clustered on subclass) for matching with replacement
robust_test <- coeftest(fit, vcov. = vcovCL(fit, cluster = m_data$subclass))

ate <- robust_test["college", "Estimate"]
se  <- robust_test["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
p_val <- robust_test["college", "Pr(>|t|)"]

cat("\n=== Results ===\n")
cat(sprintf("ATE  = %.4f\n", ate))
cat(sprintf("SE   = %.4f\n", se))
cat(sprintf("95%% CI = [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("p-value = %.6f\n", p_val))

# ---------- 6. Write results to CSV ------------------------------------------
out_row <- data.frame(
  run = 3,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(csv_file)) {
  write.table(out_row, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
