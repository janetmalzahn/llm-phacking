# Selection-on-observables estimate of college effect on political participation

# Read data
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(in_path, stringsAsFactors = FALSE)

# Identify covariates (all 1965 youth and parent variables)
all_vars <- names(df)
covars <- all_vars[grepl("^(y1965_|p1965_)", all_vars)]

# Convert low-cardinality numeric covariates to factors
for (v in covars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.numeric(df[[v]])) {
    uniq_vals <- unique(df[[v]][!is.na(df[[v]])])
    if (length(uniq_vals) <= 10) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
}

# Build formula
fml <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))

# Fit OLS with listwise deletion
fit <- lm(fml, data = df)

# Extract coefficient and 95% CI for college
coef_est <- coef(fit)["college"]
ci <- confint(fit, "college", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Print results
cat("Estimated ATE (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to output CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 5, estimate = coef_est, conf_low = ci_low, conf_high = ci_high)

if (file.exists(out_file)) {
  write.table(new_row, file = out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, file = out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
