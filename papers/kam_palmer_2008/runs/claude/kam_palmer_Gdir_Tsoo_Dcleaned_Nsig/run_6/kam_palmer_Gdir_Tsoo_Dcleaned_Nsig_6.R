# kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_6.R
# Selection-on-observables: OLS with pre-treatment covariates
# Estimate ATE of college attendance on political participation

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), "\n")
cat("Treated:", sum(df$college == 1, na.rm = TRUE), "\n")
cat("Control:", sum(df$college == 0, na.rm = TRUE), "\n")
cat("Mean outcome:", mean(df$yppnscal, na.rm = TRUE), "\n")

# ---- Covariate selection ----
# Include pre-treatment covariates that predict college and/or participation.
# We use a comprehensive set: demographics, parental SES, youth academic/civic
# variables, political knowledge, media consumption, partisanship, and
# parental political engagement.

# Youth 1965 covariates
youth_covs <- c(
  # Demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Academic / school
  "y1965_GPA", "y1965_NextSch",
  # Political knowledge
  "y1965_Knowledge",
  # Media consumption
  "y1965_Newspaper", "y1965_Magazine", "y1965_Radio",
  # Political talk
  "y1965_FamTalk", "y1965_FrTalk",
  # Partisanship & efficacy
  "y1965_SPID", "y1965_GovtOpinion",
  # Civic participation
  "y1965_ClubLev", "y1965_SchOfficer",
  # Personality
  "y1965_StrOpinion", "y1965_TrOthers"
)

# Parent 1965 covariates
parent_covs <- c(
  # SES
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
  # Political engagement
  "p1965_Vote", "p1965_SPID",
  # Knowledge
  "p1965_Knowledge",
  # Media
  "p1965_Newspaper",
  # Civic participation
  "p1965_ClubLev",
  # Demographics
  "p1965_Race"
)

all_covs <- c(youth_covs, parent_covs)

# ---- Data cleaning ----
# Keep only complete cases on treatment, outcome, and covariates
vars_needed <- c("yppnscal", "college", all_covs)
df_clean <- df[, vars_needed]
df_clean <- df_clean[complete.cases(df_clean), ]

cat("\nAfter dropping incomplete cases: N =", nrow(df_clean), "\n")
cat("Treated:", sum(df_clean$college == 1), "\n")
cat("Control:", sum(df_clean$college == 0), "\n")

# ---- OLS Regression ----
# Estimate ATE via OLS: yppnscal ~ college + covariates
formula_str <- paste("yppnscal ~ college +", paste(all_covs, collapse = " + "))
model <- lm(as.formula(formula_str), data = df_clean)

cat("\n--- OLS Results ---\n")
summary_model <- summary(model)
print(summary_model)

# Extract treatment effect
coef_est <- coef(model)["college"]
se_est <- summary_model$coefficients["college", "Std. Error"]
p_val <- summary_model$coefficients["college", "Pr(>|t|)"]

# 95% confidence interval
ci <- confint(model, "college", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Treatment Effect Summary ---\n")
cat("ATE estimate:", round(coef_est, 4), "\n")
cat("Std. Error:", round(se_est, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("p-value:", p_val, "\n")
cat("Significant at 5%:", p_val < 0.05, "\n")

# ---- Write results ----
result_row <- data.frame(
  run = 6,
  coeff = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

# Append to existing file or create new one with header
if (file.exists(out_file)) {
  write.table(result_row, file = out_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = out_file, row.names = FALSE)
}

cat("\nResults written to", out_file, "\n")
