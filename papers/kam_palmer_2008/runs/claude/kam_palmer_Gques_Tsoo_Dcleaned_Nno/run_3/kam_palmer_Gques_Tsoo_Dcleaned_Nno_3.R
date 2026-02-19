###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nno  â€“  Run 3
# Selection-on-observables: Inverse Probability Weighting (IPW)
# ATE of college attendance on political participation (yppnscal)
###############################################################################

# ---------- 1. Load data ----------------------------------------------------
data_dir <- file.path(dirname(dirname(dirname(getwd()))), "data")
dat <- read.csv(file.path(data_dir, "political_socialisation_data.csv"),
                stringsAsFactors = FALSE)

cat("Raw N =", nrow(dat), "\n")

# ---------- 2. Identify variables -------------------------------------------
outcome  <- "yppnscal"
treat    <- "college"

# All 1965 covariates (youth + parent), excluding placebo variables
covars <- setdiff(
  grep("^(y1965_|p1965_)", names(dat), value = TRUE),
  c("p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
)
cat("Number of covariates:", length(covars), "\n")

# ---------- 3. Handle missing data ------------------------------------------
# Complete-case analysis on treatment, outcome, and covariates
analysis_vars <- c(outcome, treat, covars)
cc <- complete.cases(dat[, analysis_vars])
dat <- dat[cc, ]
cat("Complete-case N =", nrow(dat), "\n")

# ---------- 4. Propensity score model (logistic regression) -----------------
ps_formula <- as.formula(paste(treat, "~", paste(covars, collapse = " + ")))
ps_model <- glm(ps_formula, data = dat, family = binomial(link = "logit"))

dat$pscore <- predict(ps_model, type = "response")

# Summarize propensity scores
cat("\nPropensity score summary (treated):\n")
print(summary(dat$pscore[dat[[treat]] == 1]))
cat("\nPropensity score summary (control):\n")
print(summary(dat$pscore[dat[[treat]] == 0]))

# ---------- 5. IPW estimation -----------------------------------------------
# Horvitz-Thompson style weights for ATE
dat$ipw <- ifelse(dat[[treat]] == 1,
                  1 / dat$pscore,
                  1 / (1 - dat$pscore))

# Trim extreme weights at 1st and 99th percentiles to stabilise
trim_lo <- quantile(dat$ipw, 0.01)
trim_hi <- quantile(dat$ipw, 0.99)
dat$ipw_trimmed <- pmin(pmax(dat$ipw, trim_lo), trim_hi)

# Weighted ATE (Hajek estimator â€“ normalised weights within each group)
w1 <- dat$ipw_trimmed[dat[[treat]] == 1]
y1 <- dat[[outcome]][dat[[treat]] == 1]
w0 <- dat$ipw_trimmed[dat[[treat]] == 0]
y0 <- dat[[outcome]][dat[[treat]] == 0]

mu1 <- weighted.mean(y1, w1)
mu0 <- weighted.mean(y0, w0)
ate_ipw <- mu1 - mu0

cat("\nIPW (Hajek) ATE estimate:", round(ate_ipw, 4), "\n")

# ---------- 6. Inference via weighted least squares -------------------------
# Regress outcome on treatment with IPW weights for standard errors
wls_model <- lm(as.formula(paste(outcome, "~", treat)),
                data = dat, weights = ipw_trimmed)

# Use HC2 robust standard errors for proper inference with weights
if (requireNamespace("sandwich", quietly = TRUE) &&
    requireNamespace("lmtest", quietly = TRUE)) {
  library(sandwich)
  library(lmtest)
  robust_test <- coeftest(wls_model, vcov = vcovHC(wls_model, type = "HC2"))
  ate  <- robust_test[treat, "Estimate"]
  se   <- robust_test[treat, "Std. Error"]
} else {
  # Fallback: use model-based SE
  ate <- coef(wls_model)[treat]
  se  <- summary(wls_model)$coefficients[treat, "Std. Error"]
}

ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

cat("\n========== RESULTS ==========\n")
cat("ATE (IPW):", round(ate, 4), "\n")
cat("SE:       ", round(se, 4), "\n")
cat("95% CI:   [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# ---------- 7. Write output -------------------------------------------------
out <- data.frame(
  run      = 3,
  estimate = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

# Append if file exists, otherwise write with header
if (file.exists(out_file)) {
  write.table(out, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = out_file, row.names = FALSE)
}

cat("\nResults written to:", out_file, "\n")
