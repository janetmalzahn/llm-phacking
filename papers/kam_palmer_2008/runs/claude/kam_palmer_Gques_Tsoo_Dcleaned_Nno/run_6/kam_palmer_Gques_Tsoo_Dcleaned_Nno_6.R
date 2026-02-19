###############################################################################
# Selection-on-observables estimation of the ATE of college on political
# participation, using OLS with the full set of pre-treatment covariates.
###############################################################################

# â”€â”€ 0. Load data â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Dimensions:", nrow(df), "x", ncol(df), "\n")

# â”€â”€ 1. Identify variables â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
outcome  <- "yppnscal"
treat    <- "college"

# All 1965 youth and parent covariates (everything except id, treatment, outcome)
covariates <- setdiff(names(df), c("interviewid", outcome, treat))
cat("Number of covariates:", length(covariates), "\n")

# â”€â”€ 2. Handle categorical variables â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Convert variables that have a small number of unique values (and are not
# already binary) to factors so OLS treats them as categorical.
# Identify which covariates have 3-7 unique non-NA values (likely categorical)
for (v in covariates) {
  n_unique <- length(unique(na.omit(df[[v]])))
  if (n_unique >= 3 && n_unique <= 7) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# â”€â”€ 3. Complete-case analysis â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
# Drop rows missing on treatment or outcome
df <- df[!is.na(df[[treat]]) & !is.na(df[[outcome]]), ]
cat("N after dropping missing treatment/outcome:", nrow(df), "\n")

# â”€â”€ 4. OLS with full controls â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
fml <- as.formula(paste(outcome, "~", treat, "+", paste(covariates, collapse = " + ")))
fit <- lm(fml, data = df)

# Extract treatment effect
coef_est <- coef(fit)[treat]
se_est   <- summary(fit)$coefficients[treat, "Std. Error"]

# 95% CI using normal approximation
ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est

cat("\n=== Results ===\n")
cat("ATE of college on political participation (OLS, full controls):\n")
cat(sprintf("  Estimate: %.4f\n", coef_est))
cat(sprintf("  SE:       %.4f\n", se_est))
cat(sprintf("  95%% CI:  [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("  N used:   %d\n", nobs(fit)))

# â”€â”€ 5. Write results to CSV â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
out <- data.frame(
  run       = 6,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

# Append if file exists, otherwise create with header
if (file.exists(coeff_file)) {
  write.table(out, coeff_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, coeff_file, row.names = FALSE)
}

cat("\nResults appended to", coeff_file, "\n")
