# Selection on Observables: Effect of College on Political Participation
# Propensity Score Matching approach using pre-treatment (1965) covariates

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

cat("Full dataset dimensions:", dim(df), "\n")
cat("Treatment distribution:\n")
print(table(df$college, useNA = "always"))
cat("Outcome summary:\n")
print(summary(df$yppnscal))

# -------------------------------------------------------------------
# Covariate selection: use key pre-treatment covariates that predict
# both college attendance and political participation
# -------------------------------------------------------------------

# Demographics and SES (strong confounders of college attendance)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone",
               "p1965_EducHH", "p1965_FInc", "p1965_OwnHome")

# Youth academic/school variables (strongly predict college)
school_vars <- c("y1965_GPA", "y1965_NextSch", "y1965_Knowledge")

# Youth civic engagement (predicts participation)
civic_vars <- c("y1965_ClubLev", "y1965_SchOfficer")

# Parental political participation (predicts both)
parent_pol_vars <- c("p1965_Vote", "p1965_SPID", "p1965_ClubLev")

# Youth political engagement
youth_pol_vars <- c("y1965_SPID", "y1965_FamTalk", "y1965_Newspaper")

all_covs <- c(demo_vars, school_vars, civic_vars, parent_pol_vars, youth_pol_vars)

# Keep only relevant columns
vars_needed <- c("yppnscal", "college", all_covs)
df_analysis <- df[, vars_needed]

# Drop rows with missing values
df_complete <- na.omit(df_analysis)
cat("\nComplete cases:", nrow(df_complete), "\n")
cat("Treatment in complete cases:\n")
print(table(df_complete$college))

# -------------------------------------------------------------------
# Propensity Score Matching: 1:1 nearest neighbor with replacement
# -------------------------------------------------------------------

psm_formula <- as.formula(paste("college ~", paste(all_covs, collapse = " + ")))

m_out <- matchit(psm_formula,
                 data = df_complete,
                 method = "nearest",
                 distance = "logit",
                 replace = TRUE,
                 ratio = 1)

cat("\nMatching summary:\n")
print(summary(m_out))

# Extract matched data
md <- match.data(m_out)

# -------------------------------------------------------------------
# Estimate ATE on the matched sample with robust SEs
# -------------------------------------------------------------------

fit <- lm(yppnscal ~ college, data = md, weights = weights)
robust_fit <- coeftest(fit, vcov. = vcovHC(fit, type = "HC2"))

cat("\nRobust regression on matched data:\n")
print(robust_fit)

# Extract coefficient and confidence interval
ate <- robust_fit["college", "Estimate"]
se  <- robust_fit["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se
p_val <- robust_fit["college", "Pr(>|t|)"]

cat("\n=== RESULTS ===\n")
cat(sprintf("ATE estimate: %.4f\n", ate))
cat(sprintf("95%% CI: [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("p-value: %.6f\n", p_val))
cat(sprintf("Significant at 0.05: %s\n", ifelse(p_val < 0.05, "YES", "NO")))

# -------------------------------------------------------------------
# Write output
# -------------------------------------------------------------------

out <- data.frame(
  run = 9,
  estimate = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv\n")
