# Selection-on-observables estimate for college attendance effect on political participation

# Load data
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found: ", data_path)
}

raw <- read.csv(data_path, stringsAsFactors = FALSE)

# Define variables
outcome <- "yppnscal"
treat <- "college"

covars <- names(raw)[grepl("^(y1965_|p1965_)", names(raw))]
# Ensure outcome and treatment are not in covariates
covars <- setdiff(covars, c(outcome, treat))

# Coerce character covariates to factors
for (v in covars) {
  if (is.character(raw[[v]])) {
    raw[[v]] <- as.factor(raw[[v]])
  }
}

# Keep complete cases for outcome, treatment, and covariates
vars_needed <- c(outcome, treat, covars)
complete_idx <- stats::complete.cases(raw[, vars_needed])

if (sum(complete_idx) == 0) {
  stop("No complete cases after filtering.")
}

dat <- raw[complete_idx, vars_needed]

# Fit linear regression adjustment model
fml <- stats::as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))
model <- stats::lm(fml, data = dat)

# Extract treatment effect and 95% CI
est <- coef(model)[treat]
se <- summary(model)$coefficients[treat, "Std. Error"]
ci_lower <- est - 1.96 * se
ci_upper <- est + 1.96 * se

# Report estimate
cat("ATE (college) estimate:", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

row <- data.frame(
  run = 6,
  estimate = est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(out_file)) {
  write.csv(row, out_file, row.names = FALSE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

