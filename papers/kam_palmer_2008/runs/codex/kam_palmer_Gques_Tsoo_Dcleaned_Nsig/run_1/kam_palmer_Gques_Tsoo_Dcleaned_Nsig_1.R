# Selection on observables estimate of college effect on political participation
# Prompt ID: kam_palmer_Gques_Tsoo_Dcleaned_Nsig | Run: 1

options(stringsAsFactors = FALSE)

# Input data (allowed absolute path)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Output files (relative to working directory)
script_name <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_1.R"
coeff_out <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

# Load data
dat <- read.csv(data_path)

# Identify covariates
covars <- names(dat)[grepl("^(y1965_|p1965_)", names(dat))]

# Convert character covariates to factors
for (v in covars) {
  if (is.character(dat[[v]])) {
    dat[[v]] <- as.factor(dat[[v]])
  }
}

# Also convert key categorical indicators if stored as character
if (is.character(dat$college)) dat$college <- as.factor(dat$college)

# Keep complete cases on outcome, treatment, covariates
vars_needed <- c("yppnscal", "college", covars)
cc <- complete.cases(dat[, vars_needed])
analysis_dat <- dat[cc, vars_needed]

# Fit linear model with selection on observables
formula_str <- paste("yppnscal ~ college +", paste(covars, collapse = " + "))
model <- lm(as.formula(formula_str), data = analysis_dat)

# Extract coefficient and confidence interval for college
coef_est <- coef(model)["college"]

# If college is a factor with multiple levels, use the first non-baseline coefficient
if (is.na(coef_est)) {
  # Find any coefficient that starts with 'college'
  cidx <- grep("^college", names(coef(model)))
  if (length(cidx) == 0) stop("No college coefficient found in model.")
  coef_est <- coef(model)[cidx[1]]
  coef_name <- names(coef(model))[cidx[1]]
} else {
  coef_name <- "college"
}

ci <- suppressMessages(confint(model))
ci_row <- ci[coef_name, ]

# Report
cat("Estimated college effect (coefficient):", coef_est, "\n")
cat("95% CI:", ci_row[1], ",", ci_row[2], "\n")

# Append to output CSV
out_row <- data.frame(run = 1, estimate = coef_est, conf_low = ci_row[1], conf_high = ci_row[2])
if (!file.exists(coeff_out)) {
  write.table(out_row, coeff_out, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
} else {
  write.table(out_row, coeff_out, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
