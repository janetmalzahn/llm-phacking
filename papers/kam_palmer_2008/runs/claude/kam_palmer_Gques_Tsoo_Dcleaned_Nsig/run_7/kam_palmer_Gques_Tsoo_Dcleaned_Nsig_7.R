###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nsig_7.R
#
# Selection-on-observables estimation of the ATE of college attendance
# on political participation (yppnscal), using propensity score matching.
###############################################################################

# --- 0. Libraries -----------------------------------------------------------
if (!requireNamespace("MatchIt", quietly = TRUE)) install.packages("MatchIt", repos = "https://cloud.r-project.org")
library(MatchIt)

# --- 1. Load data ------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Raw N:", nrow(df), "\n")

# --- 2. Variable preparation ------------------------------------------------
# Treatment
df$treat <- df$college

# Outcome
df$outcome <- df$yppnscal

# Select pre-treatment covariates -- a broad set covering demographics, SES,
# political engagement, knowledge, personality, and school/civic participation.
covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth cognitive / media
  "y1965_PubAff", "y1965_Newspaper", "y1965_Radio", "y1965_Magazine",
  "y1965_FamTalk", "y1965_FrTalk", "y1965_AdultTalk",
  # Youth partisanship & efficacy
  "y1965_PID", "y1965_SPID",
  "y1965_GovtOpinion", "y1965_GovtCrook", "y1965_GovtWaste",
  "y1965_TrGovt", "y1965_GovtSmart", "y1965_Govt4All",
  # Youth personality
  "y1965_LifeWish", "y1965_GLuck", "y1965_FPlans", "y1965_WinArg",
  "y1965_StrOpinion", "y1965_MChange", "y1965_TrOthers",
  "y1965_OthHelp", "y1965_OthFair",
  # Youth political knowledge
  "y1965_Knowledge",
  # Youth school & civic participation
  "y1965_NextSch", "y1965_GPA", "y1965_ClubLev",
  # Parent demographics
  "p1965_Gen", "p1965_Race",
  # Parent SES
  "p1965_Employ", "p1965_EducHH", "p1965_EducW",
  "p1965_FInc", "p1965_HHInc", "p1965_OwnHome",
  # Parent media
  "p1965_Newspaper", "p1965_Radio", "p1965_TV", "p1965_Magazine",
  # Parent partisanship & participation
  "p1965_PID", "p1965_SPID", "p1965_Vote", "p1965_Persuade",
  "p1965_Rally", "p1965_OthAct", "p1965_PolClub", "p1965_Button", "p1965_Money",
  # Parent efficacy
  "p1965_GovtOpinion", "p1965_GovtCrook", "p1965_GovtWaste",
  "p1965_TrGovt", "p1965_GovtSmart", "p1965_Govt4All",
  # Parent personality
  "p1965_LifeWish", "p1965_GLuck", "p1965_FPlans", "p1965_WinArg",
  "p1965_StrOpinion", "p1965_MChange", "p1965_TrOthers",
  "p1965_OthHelp", "p1965_OthFair",
  # Parent civic participation
  "p1965_ClubLev",
  # Parent knowledge
  "p1965_Knowledge"
)

# Keep only needed columns and do complete-case analysis
analysis_vars <- c("treat", "outcome", covariates)
df_ana <- df[, analysis_vars]
df_ana <- df_ana[complete.cases(df_ana), ]
cat("Analysis N (complete cases):", nrow(df_ana), "\n")
cat("Treated:", sum(df_ana$treat == 1), " Control:", sum(df_ana$treat == 0), "\n")

# --- 3. Propensity Score Matching --------------------------------------------
# Build the PS formula
ps_formula <- as.formula(paste("treat ~", paste(covariates, collapse = " + ")))

# Nearest-neighbor 1:1 matching with replacement on the propensity score
m_out <- matchit(
  ps_formula,
  data    = df_ana,
  method  = "nearest",
  distance = "logit",
  replace = TRUE,
  ratio   = 1
)

cat("\nMatch summary:\n")
print(summary(m_out))

# --- 4. Extract matched data and estimate ATE --------------------------------
m_data <- match.data(m_out)

# Weighted OLS on the matched sample (weights from matching)
fit <- lm(outcome ~ treat, data = m_data, weights = weights)
cat("\nWeighted regression on matched data:\n")
print(summary(fit))

ate <- coef(fit)["treat"]
se  <- summary(fit)$coefficients["treat", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n--- Results ---\n")
cat(sprintf("ATE  = %.4f\n", ate))
cat(sprintf("SE   = %.4f\n", se))
cat(sprintf("95%% CI = [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("p-value = %.6f\n", summary(fit)$coefficients["treat", "Pr(>|t|)"]))

# --- 5. Write results to CSV ------------------------------------------------
out_row <- data.frame(
  run        = 7,
  estimate   = ate,
  ci_lower   = ci_lower,
  ci_upper   = ci_upper
)

coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

# Check if file exists; if so, append without header
if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults appended to", coeff_file, "\n")
