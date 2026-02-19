###############################################################################
# Run 9: Selection-on-observables estimation of the ATE of college on
# political participation (yppnscal) using propensity score matching
# with bias-corrected estimates via MatchIt.
#
# Approach: 1:1 nearest-neighbor matching on propensity score (with
#           replacement), caliper = 0.2*SD(logit pscore), then OLS on
#           the matched sample for bias correction. Full pre-treatment
#           covariate set from 1965.
###############################################################################

# ---- Load packages ----------------------------------------------------------
if (!requireNamespace("MatchIt", quietly = TRUE)) install.packages("MatchIt", repos = "https://cloud.r-project.org")
library(MatchIt)

if (!requireNamespace("sandwich", quietly = TRUE)) install.packages("sandwich", repos = "https://cloud.r-project.org")
if (!requireNamespace("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")
library(sandwich)
library(lmtest)

# ---- Load data --------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Raw dimensions:", nrow(df), "x", ncol(df), "\n")

# ---- Identify variables -----------------------------------------------------
outcome  <- "yppnscal"
treat    <- "college"

# All pre-treatment covariates, excluding identifiers, treatment, outcome,
# and placebo variables
exclude <- c("interviewid", outcome, treat,
             "p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo")
covariates <- setdiff(names(df), exclude)

cat("Number of covariates:", length(covariates), "\n")

# ---- Handle missing data ----------------------------------------------------
# Convert character columns to numeric (e.g., NAs encoded as strings)
for (v in names(df)) {
  if (is.character(df[[v]])) {
    df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
  }
}

# Drop rows missing outcome or treatment
df <- df[complete.cases(df[, c(outcome, treat)]), ]
cat("N after requiring complete outcome/treatment:", nrow(df), "\n")

# Impute missing covariates with median and add missingness indicators
for (v in covariates) {
  if (any(is.na(df[[v]]))) {
    med_val <- median(df[[v]], na.rm = TRUE)
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- med_val
    covariates <- c(covariates, miss_flag)
  }
}

cat("Treated:", sum(df[[treat]]), "  Control:", sum(1 - df[[treat]]), "\n")

# ---- Propensity score matching via MatchIt ----------------------------------
ps_formula <- as.formula(paste(treat, "~", paste(covariates, collapse = " + ")))

set.seed(42)
m_out <- matchit(
  ps_formula,
  data = df,
  method = "nearest",
  distance = "glm",          # logistic propensity score
  replace = TRUE,             # matching with replacement
  ratio = 1,                  # 1:1
  caliper = 0.2               # 0.2 SD of logit pscore (MatchIt default scale)
)

cat("\nMatch summary:\n")
print(summary(m_out, un = FALSE))

# ---- Extract matched data ---------------------------------------------------
m_data <- match.data(m_out)
cat("\nMatched sample size:", nrow(m_data), "\n")

# ---- Estimate ATE on matched sample ----------------------------------------
# OLS on matched sample with matching weights and full covariates for
# bias correction (Ho et al. 2007 recommended approach)
out_formula <- as.formula(paste(outcome, "~", treat, "+",
                                paste(covariates, collapse = " + ")))
fit <- lm(out_formula, data = m_data, weights = weights)

# Cluster-robust standard errors, clustering on matched pair (subclass)
ct <- coeftest(fit, vcov. = vcovCL(fit, cluster = m_data$subclass))
ate_est <- ct[treat, "Estimate"]
se_est  <- ct[treat, "Std. Error"]

ci_lo <- ate_est - qnorm(0.975) * se_est
ci_hi <- ate_est + qnorm(0.975) * se_est

cat("\n========================================\n")
cat("Propensity Score Matching (bias-corrected) Results:\n")
cat(sprintf("ATE estimate: %.4f\n", ate_est))
cat(sprintf("SE (cluster-robust): %.4f\n", se_est))
cat(sprintf("95%% CI: [%.4f, %.4f]\n", ci_lo, ci_hi))
cat("========================================\n")

# ---- Write results to CSV ---------------------------------------------------
out_row <- data.frame(
  run     = 9,
  coef    = ate_est,
  ci_low  = ci_lo,
  ci_high = ci_hi
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
