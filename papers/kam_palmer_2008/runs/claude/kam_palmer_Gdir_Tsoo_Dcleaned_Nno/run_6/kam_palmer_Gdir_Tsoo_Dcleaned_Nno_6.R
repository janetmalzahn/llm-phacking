##############################################################################
# kam_palmer_Gdir_Tsoo_Dcleaned_Nno  â€“  Run 6
# Selection-on-observables: OLS with full covariate adjustment
##############################################################################

# ---------- 1. Load data ---------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
dat <- read.csv(data_path, stringsAsFactors = FALSE)

# ---------- 2. Identify variables ------------------------------------------
outcome  <- "yppnscal"
treatment <- "college"

# All pre-treatment covariates (youth 1965 + parent 1965, excluding placebo & ID)
covs <- setdiff(
  names(dat),
  c("interviewid", outcome, treatment,
    "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
)

# ---------- 3. Handle missing data -----------------------------------------
# Convert any non-numeric values to NA
for (v in c(outcome, treatment, covs)) {
  dat[[v]] <- suppressWarnings(as.numeric(dat[[v]]))
}

# Drop rows missing outcome or treatment
dat <- dat[complete.cases(dat[, c(outcome, treatment)]), ]

# For covariates, impute missing values with column medians
for (v in covs) {
  if (any(is.na(dat[[v]]))) {
    med_val <- median(dat[[v]], na.rm = TRUE)
    dat[[v]][is.na(dat[[v]])] <- med_val
  }
}

cat("Sample size after cleaning:", nrow(dat), "\n")
cat("Treated:", sum(dat[[treatment]] == 1),
    " Control:", sum(dat[[treatment]] == 0), "\n")

# ---------- 4. OLS regression with full covariate adjustment ----------------
fmla <- as.formula(paste(outcome, "~", treatment, "+", paste(covs, collapse = " + ")))
fit <- lm(fmla, data = dat)

# Extract ATE (coefficient on college)
coef_est <- coef(fit)[treatment]
se_est   <- summary(fit)$coefficients[treatment, "Std. Error"]

# 95% confidence interval
ci_lower <- coef_est - qnorm(0.975) * se_est
ci_upper <- coef_est + qnorm(0.975) * se_est

cat("\n--- Results ---\n")
cat("ATE estimate:", round(coef_est, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")
cat("SE:", round(se_est, 4), "\n")

# ---------- 5. Write results -----------------------------------------------
out <- data.frame(
  run    = 6,
  coeff  = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(coeff_file)) {
  existing <- read.csv(coeff_file, stringsAsFactors = FALSE)
  out <- rbind(existing, out)
}
write.csv(out, coeff_file, row.names = FALSE)

cat("\nResults appended to", coeff_file, "\n")
