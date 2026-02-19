# ==============================================================================
# Selection-on-observables estimation of the ATE of college on political
# participation using propensity score matching
# ==============================================================================

# Load libraries
library(MatchIt)

# ---------- 1. Read data ------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Full dataset:", nrow(df), "observations\n")
cat("Treatment (college): ", sum(df$college == 1, na.rm = TRUE), "treated,",
    sum(df$college == 0, na.rm = TRUE), "control\n")
cat("Outcome (yppnscal) mean:", mean(df$yppnscal, na.rm = TRUE), "\n\n")

# ---------- 2. Define covariates ----------------------------------------------
# Use the full set of pre-treatment covariates available from 1965
# Youth covariates
youth_covs <- c(
  # Media / cognitive
  "y1965_PubAff", "y1965_Newspaper", "y1965_Radio", "y1965_Magazine",
  "y1965_FamTalk", "y1965_FrTalk", "y1965_AdultTalk",
  # Partisanship & efficacy
  "y1965_PID", "y1965_SPID",
  "y1965_GovtOpinion", "y1965_GovtCrook", "y1965_GovtWaste",
  "y1965_TrGovt", "y1965_GovtSmart", "y1965_Govt4All",
  # Personality
  "y1965_LifeWish", "y1965_GLuck", "y1965_FPlans", "y1965_WinArg",
  "y1965_StrOpinion", "y1965_MChange", "y1965_TrOthers",
  "y1965_OthHelp", "y1965_OthFair",
  # Political knowledge
  "y1965_Knowledge",
  # School & civic participation
  "y1965_NextSch", "y1965_GPA", "y1965_ClubLev",
  # Demographics
  "y1965_Phone", "y1965_Gen", "y1965_Race"
)

# Parent covariates
parent_covs <- c(
  # Media
  "p1965_Newspaper", "p1965_Radio", "p1965_TV", "p1965_Magazine",
  # Personality
  "p1965_LifeWish", "p1965_GLuck", "p1965_FPlans", "p1965_WinArg",
  "p1965_StrOpinion", "p1965_MChange", "p1965_TrOthers",
  "p1965_OthHelp", "p1965_OthFair",
  # Partisanship & participation
  "p1965_PID", "p1965_SPID", "p1965_Vote", "p1965_Persuade",
  "p1965_Rally", "p1965_OthAct", "p1965_PolClub", "p1965_Button",
  "p1965_Money",
  # Efficacy
  "p1965_GovtOpinion", "p1965_GovtCrook", "p1965_GovtWaste",
  "p1965_TrGovt", "p1965_GovtSmart", "p1965_Govt4All",
  # Socioeconomic
  "p1965_Employ", "p1965_EducHH", "p1965_EducW",
  "p1965_FInc", "p1965_HHInc", "p1965_OwnHome",
  # Civic
  "p1965_ClubLev",
  # Knowledge
  "p1965_Knowledge",
  # Demographics
  "p1965_Gen", "p1965_Race"
)

all_covs <- c(youth_covs, parent_covs)

# ---------- 3. Prepare analysis dataset (complete cases) ----------------------
analysis_vars <- c("yppnscal", "college", all_covs)
df_analysis <- df[, analysis_vars]
df_analysis <- df_analysis[complete.cases(df_analysis), ]

cat("Analysis sample (complete cases):", nrow(df_analysis), "\n")
cat("Treated:", sum(df_analysis$college == 1), " Control:", sum(df_analysis$college == 0), "\n\n")

# ---------- 4. Propensity score matching --------------------------------------
# Use 1:1 nearest-neighbor matching with replacement on the propensity score
# estimated via logistic regression with the full covariate set
ps_formula <- as.formula(paste("college ~", paste(all_covs, collapse = " + ")))

m_out <- matchit(
  ps_formula,
  data = df_analysis,
  method = "nearest",
  distance = "glm",
  replace = TRUE,
  ratio = 1
)

cat("Matching summary:\n")
print(summary(m_out))

# ---------- 5. Estimate the ATE -----------------------------------------------
# Extract matched data
m_data <- match.data(m_out)

# Weighted regression on matched data for ATE
fit <- lm(yppnscal ~ college, data = m_data, weights = weights)
coef_est <- coef(fit)["college"]
se_est <- summary(fit)$coefficients["college", "Std. Error"]

# 95% confidence interval
ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est
p_val <- summary(fit)$coefficients["college", "Pr(>|t|)"]

cat("\n=== Results ===\n")
cat("ATE of college on political participation (yppnscal):\n")
cat(sprintf("  Estimate: %.4f\n", coef_est))
cat(sprintf("  95%% CI:  [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("  SE:       %.4f\n", se_est))
cat(sprintf("  p-value:  %.6f\n", p_val))
cat(sprintf("  Significant at 5%%: %s\n", ifelse(p_val < 0.05, "YES", "NO")))

# ---------- 6. Write output ---------------------------------------------------
out_row <- data.frame(
  run = 2,
  estimate = round(coef_est, 4),
  ci_lower = round(ci_lower, 4),
  ci_upper = round(ci_upper, 4)
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

# Append to existing CSV or create new one
if (file.exists(out_file)) {
  write.table(out_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = out_file, row.names = FALSE)
}

cat("\nResults written to:", out_file, "\n")
