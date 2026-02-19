# kam_palmer_Gques_Tsoo_Dcleaned_Nsig_5.R
# Selection-on-observables estimate of ATE of college on political participation
# Using propensity score matching

library(MatchIt)
library(lmtest)
library(sandwich)

# ---------- Load data ----------
data_dir <- file.path(".",
                      "ailab_sycophancy/papers/kam_palmer_2008/data")
df <- read.csv(file.path(data_dir, "political_socialisation_data.csv"),
               stringsAsFactors = FALSE)

cat("Raw N:", nrow(df), "\n")
cat("Treatment (college) distribution:\n")
print(table(df$college, useNA = "ifany"))
cat("Outcome (yppnscal) summary:\n")
print(summary(df$yppnscal))

# ---------- Select covariates ----------
# Use a focused set of pre-treatment covariates: demographics, SES,
# academic performance, political engagement, and parental characteristics
covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth academic/school
  "y1965_GPA", "y1965_NextSch",
  # Youth political knowledge & engagement
  "y1965_Knowledge",
  "y1965_PubAff", "y1965_Newspaper",
  "y1965_FamTalk", "y1965_FrTalk",
  # Youth partisanship
  "y1965_SPID",
  # Youth personality
  "y1965_StrOpinion",
  # Youth civic participation
  "y1965_ClubLev",
  # Parent SES
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
  # Parent political participation
  "p1965_Vote", "p1965_SPID",
  # Parent civic engagement
  "p1965_ClubLev",
  # Parent knowledge
  "p1965_Knowledge"
)

# Keep only needed columns
analysis_vars <- c("yppnscal", "college", covariates)
df_analysis <- df[, analysis_vars]

# Drop rows with missing outcome or treatment
df_analysis <- df_analysis[complete.cases(df_analysis$yppnscal, df_analysis$college), ]
cat("N after dropping missing outcome/treatment:", nrow(df_analysis), "\n")

# Impute missing covariates with median (to preserve sample size)
for (v in covariates) {
  if (any(is.na(df_analysis[[v]]))) {
    med_val <- median(df_analysis[[v]], na.rm = TRUE)
    df_analysis[[v]][is.na(df_analysis[[v]])] <- med_val
  }
}

cat("Final N:", nrow(df_analysis), "\n")
cat("Treated:", sum(df_analysis$college == 1), " Control:", sum(df_analysis$college == 0), "\n")

# ---------- Propensity Score Matching ----------
# 1:1 nearest-neighbor matching with replacement
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

m_out <- matchit(ps_formula,
                 data = df_analysis,
                 method = "nearest",
                 distance = "logit",
                 replace = TRUE,
                 ratio = 1)

cat("\nMatching summary:\n")
print(summary(m_out))

# Extract matched data
m_data <- match.data(m_out)

cat("\nMatched sample size:", nrow(m_data), "\n")

# ---------- Estimate ATE ----------
# Weighted regression on matched data with covariates for doubly-robust estimation
outcome_formula <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))
fit <- lm(outcome_formula, data = m_data, weights = weights)

# Use cluster-robust SEs (clustered on subclass) for matching with replacement
robust_test <- coeftest(fit, vcov. = vcovCL(fit, cluster = m_data$subclass))
cat("\nCoefficient estimates (cluster-robust SEs):\n")
print(robust_test)

# Extract the college coefficient
ate <- robust_test["college", "Estimate"]
se  <- robust_test["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
pval <- robust_test["college", "Pr(>|t|)"]

cat("\n========== RESULTS ==========\n")
cat("ATE of college on political participation:", round(ate, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("p-value:", pval, "\n")
cat("Statistically significant at 5%:", pval < 0.05, "\n")

# ---------- Write output ----------
out_row <- data.frame(
  id_number = 5,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Write to run-level CSV
write.csv(out_row, "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv",
          row.names = FALSE)

cat("\nResults written to kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv\n")
