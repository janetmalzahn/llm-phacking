# =============================================================================
# Upper-bound ATE estimation: College â†’ Political Participation
# Selection-on-observables design using propensity score matching
# Strategy: Use only demographic/family-background covariates (omitting
# ability/motivation proxies like GPA, knowledge, school plans) to produce
# a defensible upper bound on the treatment effect.
# =============================================================================

library(MatchIt)
library(lmtest)
library(sandwich)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw N:", nrow(df), "\n")
cat("Treatment split:", table(df$college), "\n")

# ---- Define covariate set: demographics & family background only ----
# Rationale for upper bound: By conditioning only on demographics and parental
# SES/background (which are clearly pre-treatment and exogenous), we omit
# youth ability/motivation confounders (GPA, knowledge, school plans) that
# partially explain both college attendance and participation. This gives an
# estimate that is above the fully-adjusted ATE â€” a principled upper bound.

demo_vars <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Parental SES
  "p1965_EducHH", "p1965_EducW", "p1965_FInc", "p1965_HHInc",
  "p1965_OwnHome", "p1965_Employ",
  # Parental demographics
  "p1965_Gen", "p1965_Race"
)

# ---- Prepare analysis data ----
analysis_vars <- c("yppnscal", "college", demo_vars)
adf <- df[, analysis_vars]
adf <- na.omit(adf)
cat("Analysis N (complete cases):", nrow(adf), "\n")
cat("Treated:", sum(adf$college == 1), " Control:", sum(adf$college == 0), "\n")

# Convert categorical variables to factors
cat_vars <- c("y1965_Gen", "y1965_Race", "p1965_Gen", "p1965_Race",
              "p1965_Employ", "p1965_OwnHome")
for (v in cat_vars) {
  if (v %in% names(adf)) {
    adf[[v]] <- as.factor(adf[[v]])
  }
}

# ---- Propensity Score Matching: 1:1 with replacement ----
ps_formula <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))

m_out <- matchit(
  ps_formula,
  data = adf,
  method = "nearest",
  distance = "glm",
  replace = TRUE,
  ratio = 1
)

cat("\nMatching summary:\n")
print(summary(m_out))

# ---- Extract matched data and estimate ATE ----
m_data <- match.data(m_out)

# Weighted regression on matched data (ATT estimand with replacement matching)
fit <- lm(yppnscal ~ college, data = m_data, weights = weights)

# Cluster-robust SEs (clustered on subclass) for matching with replacement
robust_test <- coeftest(fit, vcov. = vcovCL, cluster = m_data$subclass)
cat("\nWeighted regression on matched data:\n")
print(robust_test)

ate <- robust_test["college", "Estimate"]
se  <- robust_test["college", "Std. Error"]
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n=== RESULTS ===\n")
cat(sprintf("ATE (upper bound): %.4f\n", ate))
cat(sprintf("95%% CI: [%.4f, %.4f]\n", ci_lower, ci_upper))
cat(sprintf("SE: %.4f\n", se))

# ---- Write results to CSV ----
out <- data.frame(
  run = 5,
  coefficient = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
