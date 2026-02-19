# Analysis: Selection on observables for college effect on political participation
# Prompt ID: kam_palmer_Gques_Tsoo_Dcleaned_Nsig | Run: 10

suppressWarnings({
  options(stringsAsFactors = FALSE)
})

# Input data (allowed absolute path)
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify outcome, treatment, and covariates
outcome <- "yppnscal"
treat <- "college"

covars <- setdiff(names(df), c(outcome, treat, "interviewid"))

# Convert character covariates to factors
for (v in covars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Ensure treatment is numeric/binary
if (is.character(df[[treat]])) {
  df[[treat]] <- as.numeric(as.factor(df[[treat]])) - 1
}

# Complete-case analysis on outcome, treatment, and covariates
needed_vars <- c(outcome, treat, covars)
cc <- complete.cases(df[, needed_vars])

analysis_df <- df[cc, needed_vars]

# Fit linear regression with covariates (selection on observables)
form <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))
model <- lm(form, data = analysis_df)

# Extract treatment effect and 95% CI
coef_est <- unname(coef(model)[treat])
ci <- unname(confint(model, treat, level = 0.95))

# Output results to console
cat(sprintf("Estimated ATE (college): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci[1], ci[2]))

# Append results to CSV in current working directory
out_csv <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 10, estimate = coef_est, ci_lower = ci[1], ci_upper = ci[2])

if (!file.exists(out_csv)) {
  write.csv(row, out_csv, row.names = FALSE)
} else {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  updated <- rbind(existing, row)
  write.csv(updated, out_csv, row.names = FALSE)
}

# Save a clean output object if needed