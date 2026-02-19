# kam_palmer_Gques_Tsoo_Dcleaned_Nno_10.R

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates: all 1965 youth and parent variables
covariate_names <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Basic type handling for covariates
for (v in covariate_names) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.numeric(df[[v]]) || is.integer(df[[v]])) {
    # If low number of unique values, treat as categorical
    uniq <- unique(df[[v]])
    uniq <- uniq[!is.na(uniq)]
    if (length(uniq) > 0 && length(uniq) <= 10) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
}

# Ensure treatment and outcome are present
stopifnot("college" %in% names(df), "yppnscal" %in% names(df))

# Build formula
rhs <- paste(covariate_names, collapse = " + ")
form <- as.formula(paste("yppnscal ~ college +", rhs))

# Complete cases on outcome, treatment, covariates
vars_needed <- c("yppnscal", "college", covariate_names)
cc <- complete.cases(df[, vars_needed])
analysis_df <- df[cc, vars_needed]

# Fit OLS
fit <- lm(form, data = analysis_df)

# Classical (OLS) standard errors
vc <- vcov(fit)

# Extract treatment effect
coef_est <- coef(fit)["college"]
se_est <- sqrt(vc["college", "college"])

ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est

# Report to console
cat("ATE (college):", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_row <- data.frame(
  run = 10,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
