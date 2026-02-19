# Analysis: Selection on observables (OLS with rich 1965 covariates)

# Load data
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Identify covariates
covariate_cols <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Coerce character columns to factors (keep numeric as numeric)
for (nm in covariate_cols) {
  if (is.character(df[[nm]])) {
    df[[nm]] <- factor(df[[nm]])
  }
}

# Keep required columns and drop rows with missing values
analysis_cols <- c("yppnscal", "college", covariate_cols)
analysis_df <- df[, analysis_cols]
analysis_df <- analysis_df[complete.cases(analysis_df), ]

# Fit OLS model with rich covariate adjustment
formula_str <- paste("yppnscal ~ college +", paste(covariate_cols, collapse = " + "))
model <- lm(as.formula(formula_str), data = analysis_df)

# Extract treatment effect and confidence interval
coef_est <- coef(model)["college"]
ci <- confint(model, "college", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report
cat("ATE (college) estimate:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

out_row <- data.frame(
  run = 6,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

write.table(
  out_row,
  file = out_file,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_file),
  append = file.exists(out_file)
)
