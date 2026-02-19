# Analysis script for selection-on-observables design

# Read data
infile <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(infile)) {
  stop("Input data file not found: ", infile)
}

dat <- read.csv(infile, stringsAsFactors = FALSE)

# Key variables
outcome <- "yppnscal"
treat <- "college"

if (!(outcome %in% names(dat))) stop("Missing outcome variable: ", outcome)
if (!(treat %in% names(dat))) stop("Missing treatment variable: ", treat)

# Covariates: all 1965 youth/parent variables
covars <- names(dat)[grepl("^y1965_", names(dat)) | grepl("^p1965_", names(dat))]
# Remove any accidental overlap
covars <- setdiff(covars, c(outcome, treat))

if (length(covars) == 0) stop("No covariates found with y1965_/p1965_ prefixes.")

# Coerce treatment and outcome to numeric if needed
# (Assuming college is coded 0/1 or 1/2; keep numeric)
if (is.character(dat[[treat]])) dat[[treat]] <- as.numeric(dat[[treat]])
if (is.character(dat[[outcome]])) dat[[outcome]] <- as.numeric(dat[[outcome]])

# Auto-convert low-cardinality integer variables to factors (excluding outcome/treatment)
for (v in covars) {
  if (is.character(dat[[v]])) {
    dat[[v]] <- as.factor(dat[[v]])
  } else if (is.numeric(dat[[v]]) || is.integer(dat[[v]])) {
    uniq_vals <- unique(dat[[v]])
    uniq_vals <- uniq_vals[!is.na(uniq_vals)]
    if (length(uniq_vals) > 0 && length(uniq_vals) <= 10 && all(abs(uniq_vals - round(uniq_vals)) < .Machine$double.eps^0.5)) {
      dat[[v]] <- as.factor(dat[[v]])
    }
  }
}

# Analysis dataset with complete cases
vars_needed <- c(outcome, treat, covars)
cc <- complete.cases(dat[, vars_needed])
analysis <- dat[cc, vars_needed]

# OLS regression adjustment (selection on observables)
form <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))
model <- lm(form, data = analysis)

# Extract treatment effect estimate and 95% CI
coef_est <- coef(model)[treat]
ci <- confint(model, treat, level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Report
cat("Treatment effect estimate (college):", coef_est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")
cat("N used:", nrow(analysis), "\n")

# Append results to CSV
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 1, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
