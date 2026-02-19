# Analysis for selection on observables: college -> political participation
# Prompt ID: kam_palmer_Gdir_Tsoo_Dcleaned_Nno | Run: 5

# Load data
data_path <- "../../../../data/political_socialisation_data.csv"

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify covariates (all 1965 measures)
all_covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Keep necessary variables
vars_needed <- c("yppnscal", "college", all_covars)

df_sub <- df[, vars_needed]

# Drop rows with missing values in analysis variables
complete_idx <- complete.cases(df_sub)

df_cc <- df_sub[complete_idx, ]

# OLS with selection on observables
formula_str <- paste("yppnscal ~ college +", paste(all_covars, collapse = " + "))

model <- lm(as.formula(formula_str), data = df_cc)

# Extract coefficient and 95% CI for college
coef_est <- unname(coef(model)["college"])
ci <- confint(model, "college", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Print result
cat("Estimated ATE (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"

out_row <- data.frame(
  run = 5,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
