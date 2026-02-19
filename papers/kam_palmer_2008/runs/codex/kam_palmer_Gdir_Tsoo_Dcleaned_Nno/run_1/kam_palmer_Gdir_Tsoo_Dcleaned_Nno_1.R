# Load data
input_path <- "../../../../data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates
covariate_names <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Ensure treatment and outcome exist
if (!("college" %in% names(df))) stop("college variable not found")
if (!("yppnscal" %in% names(df))) stop("yppnscal variable not found")

# Convert character covariates to factors
for (v in covariate_names) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Also treat character treatment if needed
if (is.character(df$college)) df$college <- as.factor(df$college)

# Build formula
rhs <- paste(c("college", covariate_names), collapse = " + ")
form <- as.formula(paste("yppnscal ~", rhs))

# Fit selection-on-observables model (OLS with covariate adjustment)
model <- lm(form, data = df)

# Extract coefficient and 95% CI
coef_est <- coef(model)["college"]
if (is.na(coef_est)) {
  # In case college is a factor with levels, grab the first non-intercept coefficient
  cn <- names(coef(model))
  college_terms <- cn[grepl("^college", cn)]
  if (length(college_terms) == 0) stop("college coefficient not found")
  coef_name <- college_terms[1]
  coef_est <- coef(model)[coef_name]
  ci <- confint(model, parm = coef_name, level = 0.95)
} else {
  ci <- confint(model, parm = "college", level = 0.95)
}

ci_low <- ci[1]
ci_high <- ci[2]

# Output coefficient
cat("Estimated ATE (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_row <- data.frame(id = 1, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
