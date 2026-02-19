# Run 6: Selection-on-observables estimate of the effect of college on political participation
# Using propensity score matching (1:1 with replacement) with demographic and SES covariates

library(MatchIt)
library(lmtest)
library(sandwich)

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# Convert NAs
df[df == "NA"] <- NA

# ---- Covariate selection ----
# Use demographics and SES variables (strong confounders of college attendance and participation)
# plus parental political participation (key confounder)
covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth academic/school
  "y1965_GPA", "y1965_NextSch",
  # Parent SES
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
  # Parent political participation
  "p1965_Vote", "p1965_Persuade", "p1965_Rally"
)

# Keep only needed columns
keep_cols <- c("yppnscal", "college", covariates)
df_sub <- df[, keep_cols]

# Convert all to numeric
for (v in names(df_sub)) {
  df_sub[[v]] <- as.numeric(df_sub[[v]])
}

# Complete cases
df_sub <- df_sub[complete.cases(df_sub), ]

cat("Sample size after listwise deletion:", nrow(df_sub), "\n")
cat("Treated:", sum(df_sub$college == 1), "Control:", sum(df_sub$college == 0), "\n")

# ---- Propensity Score Matching: 1:1 with replacement ----
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

m_out <- matchit(
  ps_formula,
  data = df_sub,
  method = "nearest",
  distance = "logit",
  replace = TRUE,
  ratio = 1
)

cat("\nMatch summary:\n")
print(summary(m_out))

# Get matched data
m_data <- match.data(m_out)

# ---- Estimate ATE on matched data ----
# OLS on matched data with covariates, using matching weights
fit <- lm(
  as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + "))),
  data = m_data,
  weights = weights
)

# Cluster-robust SEs (clustered on subclass for matching with replacement)
robust_vcov <- vcovCL(fit, cluster = m_data$subclass)
coef_test <- coeftest(fit, vcov = robust_vcov)

cat("\nRegression on matched sample:\n")
print(coef_test)

# Extract college coefficient
est <- coef_test["college", "Estimate"]
se  <- coef_test["college", "Std. Error"]

# 95% CI
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

cat("\n--- Results ---\n")
cat("ATE estimate:", est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", coef_test["college", "Pr(>|t|)"], "\n")

# ---- Write output ----
out <- data.frame(
  run = 6,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.csv(out, "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv\n")
