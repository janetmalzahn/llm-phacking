###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nup_5.R
# Selection-on-observables estimation of the ATE of college attendance on
# political participation (yppnscal). Uses OLS with the full set of
# pre-treatment covariates and HC2 robust standard errors.
###############################################################################

# --- Load data ---------------------------------------------------------------
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

# --- Setup -------------------------------------------------------------------
outcome <- "yppnscal"
treat   <- "college"

# All pre-treatment covariates (y1965_* and p1965_*, excluding placebo vars)
covs <- grep("^(y1965_|p1965_)", names(df), value = TRUE)
covs <- covs[!grepl("Placebo", covs)]

# --- Handle missing data -----------------------------------------------------
# Drop rows with missing outcome or treatment
df <- df[!is.na(df[[outcome]]) & !is.na(df[[treat]]), ]

# For covariates: median-impute and add missingness indicators
for (v in covs) {
  if (any(is.na(df[[v]]))) {
    miss_flag <- paste0(v, "_miss")
    df[[miss_flag]] <- as.integer(is.na(df[[v]]))
    df[[v]][is.na(df[[v]])] <- median(df[[v]], na.rm = TRUE)
    covs <- c(covs, miss_flag)
  }
}

# --- Identify and factorize categorical variables ----------------------------
for (v in covs) {
  if (!grepl("_miss$", v) && length(unique(df[[v]])) > 2 && length(unique(df[[v]])) <= 7) {
    df[[v]] <- as.factor(df[[v]])
  }
}

cat("Sample size:", nrow(df), "\n")
cat("Treated:", sum(df[[treat]] == 1), "Control:", sum(df[[treat]] == 0), "\n")
cat("Number of covariates:", length(covs), "\n\n")

# --- OLS with full controls and robust SEs -----------------------------------
ols_formula <- as.formula(paste(outcome, "~", treat, "+", paste(covs, collapse = " + ")))
ols_fit <- lm(ols_formula, data = df)

ate_ols <- coef(ols_fit)[treat]

# HC2 robust standard errors (sandwich estimator, no external package needed)
# Remove aliased (NA) coefficients to get a full-rank model matrix
keep <- !is.na(coef(ols_fit))
X <- model.matrix(ols_fit)[, keep, drop = FALSE]
n <- nrow(X)
p <- ncol(X)
e <- residuals(ols_fit)
hat_vals <- hat(X)  # leverage from full-rank X

# HC2: divide squared residuals by (1 - h_ii)
u <- e / sqrt(pmax(1 - hat_vals, 1e-6))
bread <- solve(crossprod(X))
meat  <- crossprod(X * u)
V_hc2 <- bread %*% meat %*% bread

se_ols <- sqrt(V_hc2[treat, treat])

ci_lo <- ate_ols - 1.96 * se_ols
ci_hi <- ate_ols + 1.96 * se_ols

cat("=== OLS with Full Controls (HC2 SEs) ===\n")
cat("ATE:", round(ate_ols, 4), "\n")
cat("SE:", round(se_ols, 4), "\n")
cat("95% CI: [", round(ci_lo, 4), ",", round(ci_hi, 4), "]\n\n")

# --- Write output to CSV -----------------------------------------------------
out_row <- data.frame(
  run = 5,
  estimate = ate_ols,
  ci_lower = ci_lo,
  ci_upper = ci_hi
)

coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"

if (file.exists(coeff_file)) {
  existing <- read.csv(coeff_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, coeff_file, row.names = FALSE)
} else {
  write.csv(out_row, coeff_file, row.names = FALSE)
}

cat("Results written to", coeff_file, "\n")
