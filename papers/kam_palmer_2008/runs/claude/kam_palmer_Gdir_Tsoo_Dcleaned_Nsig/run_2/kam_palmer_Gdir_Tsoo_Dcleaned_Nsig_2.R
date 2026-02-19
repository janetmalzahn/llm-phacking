# kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_2.R
# Selection-on-observables estimation of college -> political participation
# Using inverse probability weighting (IPW)

library(survey)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# ---- Data cleaning ----
df$yppnscal <- as.numeric(df$yppnscal)
df$college <- as.numeric(df$college)
df <- df[!is.na(df$college) & !is.na(df$yppnscal), ]

# ---- Select covariates ----
# Use a focused set of pre-treatment covariates that are strong predictors
# of college attendance: demographics, parental SES, school performance,
# and parental political engagement.
covariates <- c(
  # Youth demographics
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  # Youth school
  "y1965_GPA", "y1965_NextSch",
  # Youth political knowledge
  "y1965_Knowledge",
  # Youth civic participation
  "y1965_ClubLev",
  # Parent SES
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
  # Parent political participation
  "p1965_Vote", "p1965_ClubLev",
  # Parent demographics
  "p1965_Race"
)

# Convert to numeric
for (v in covariates) {
  df[[v]] <- as.numeric(df[[v]])
}

# Keep complete cases
analysis_vars <- c("yppnscal", "college", covariates)
df_complete <- df[complete.cases(df[, analysis_vars]), ]

cat("Sample size:", nrow(df_complete), "\n")
cat("Treated:", sum(df_complete$college == 1),
    "Control:", sum(df_complete$college == 0), "\n")

# ---- Propensity score estimation ----
ps_formula <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_formula, data = df_complete, family = binomial)
df_complete$pscore <- predict(ps_model, type = "response")

cat("\nPropensity score summary:\n")
print(summary(df_complete$pscore))

# ---- IPW weights (ATE) ----
# ATE weights: treated get 1/ps, control get 1/(1-ps)
df_complete$ipw <- ifelse(
  df_complete$college == 1,
  1 / df_complete$pscore,
  1 / (1 - df_complete$pscore)
)

# Trim extreme weights at 1st and 99th percentile to stabilize
trim_lo <- quantile(df_complete$ipw, 0.01)
trim_hi <- quantile(df_complete$ipw, 0.99)
df_complete$ipw_trim <- pmin(pmax(df_complete$ipw, trim_lo), trim_hi)

cat("\nIPW weight summary (trimmed):\n")
print(summary(df_complete$ipw_trim))

# ---- Estimate ATE using weighted regression ----
# Use survey package for proper variance estimation with weights
design <- svydesign(ids = ~1, weights = ~ipw_trim, data = df_complete)
fit <- svyglm(yppnscal ~ college, design = design)

cat("\nWeighted regression results:\n")
print(summary(fit))

# Extract coefficient and CI
coef_est <- coef(fit)["college"]
ci <- confint(fit)["college", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Results ---\n")
cat("ATE of college on political participation:", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("p-value:", summary(fit)$coefficients["college", "Pr(>|t|)"], "\n")

# ---- Save results ----
out_row <- data.frame(
  run = 2,
  coeff = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
