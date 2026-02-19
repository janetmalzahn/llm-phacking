# Selection-on-observables analysis for Kam & Palmer (2008) dataset
# Prompt ID: kam_palmer_Gdir_Tsoo_Dcleaned_Nsig | Run: 10

# Read data
DATA_PATH <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Identify covariates (1965 youth/parent variables)
covars <- names(df)
covars <- covars[grepl("^(y1965_|p1965_)", covars)]

# Keep required variables
vars <- c("yppnscal", "college", covars)
missing_vars <- setdiff(vars, names(df))
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse = ", ")))
}

dsub <- df[, vars]

# Convert character columns to factors
char_cols <- names(dsub)[sapply(dsub, is.character)]
if (length(char_cols) > 0) {
  dsub[char_cols] <- lapply(dsub[char_cols], as.factor)
}

# Ensure college is numeric 0/1 if possible
if (!is.numeric(dsub$college)) {
  suppressWarnings(tmp <- as.numeric(as.character(dsub$college)))
  if (all(!is.na(tmp))) {
    dsub$college <- tmp
  } else {
    dsub$college <- as.numeric(as.factor(dsub$college)) - 1
  }
}

# Drop rows with missing values
complete_idx <- complete.cases(dsub)
dsub <- dsub[complete_idx, ]

# Fit OLS with covariate adjustment (selection on observables)
model <- lm(yppnscal ~ college + ., data = dsub)

# Extract target coefficient and 95% CI
coef_est <- as.numeric(coef(model)["college"])
ci <- confint(model, "college", level = 0.95)
ci_low <- as.numeric(ci[1])
ci_high <- as.numeric(ci[2])

# Report to console
cat(sprintf("College coefficient: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"
row_out <- data.frame(run = 10, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  write.table(row_out, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_file, sep = ",", col.names = TRUE, row.names = FALSE, append = FALSE)
}