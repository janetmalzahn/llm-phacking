# kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_5.R
# Selection on observables: PSM estimating ATE of college on political participation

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

# ---------- Data cleaning ----------
# Convert treatment and outcome to numeric
df$college <- as.numeric(df$college)
df$yppnscal <- as.numeric(df$yppnscal)

# Drop rows missing treatment or outcome
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]

# ---------- Covariate selection ----------
# Use a focused set of covariates: demographics, SES, academic preparation,
# political engagement, and knowledge â€” variables most likely to confound
# both college attendance and later political participation.

covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth academic / school plans
  "y1965_NextSch", "y1965_GPA",
  # Youth political knowledge
  "y1965_Knowledge",
  # Youth media / political engagement
  "y1965_Newspaper", "y1965_FamTalk", "y1965_FrTalk",
  # Youth partisanship
  "y1965_PID", "y1965_SPID",
  # Youth civic participation
  "y1965_ClubLev",
  # Parent SES
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
  # Parent political participation
  "p1965_Vote", "p1965_Knowledge",
  # Parent media
  "p1965_Newspaper"
)

# Keep only needed columns
keep_cols <- c("yppnscal", "college", covariates)
df <- df[, keep_cols]

# Drop rows with any missing covariates
df <- df[complete.cases(df), ]

cat("Sample size after cleaning:", nrow(df), "\n")
cat("Treated:", sum(df$college == 1), " Control:", sum(df$college == 0), "\n")

# ---------- Propensity score matching ----------
# Use 1:1 nearest neighbor matching with replacement on the propensity score
# Logistic regression for propensity score with the selected covariates

psm_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))

m <- matchit(psm_formula,
             data = df,
             method = "nearest",
             distance = "glm",
             replace = TRUE,
             ratio = 1)

summary(m)

# Extract matched data
matched_df <- match.data(m)

# ---------- Estimate ATE ----------
# Weighted regression on the matched sample with covariates for doubly-robust estimation
outcome_formula <- as.formula(paste("yppnscal ~ college +", paste(covariates, collapse = " + ")))

fit <- lm(outcome_formula, data = matched_df, weights = weights)
# Cluster-robust SEs by subclass
robust_se <- vcovCL(fit, cluster = matched_df$subclass)
coef_test <- coeftest(fit, vcov. = robust_se)

ate <- coef_test["college", "Estimate"]
se <- coef_test["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n===== Results =====\n")
cat("ATE of college on political participation:", round(ate, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("p-value:", coef_test["college", "Pr(>|t|)"], "\n")

# ---------- Write output ----------
out <- data.frame(
  run = 5,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

# Append if file exists, otherwise create with header
if (file.exists(csv_file)) {
  write.table(out, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat("Output written to", csv_file, "\n")
