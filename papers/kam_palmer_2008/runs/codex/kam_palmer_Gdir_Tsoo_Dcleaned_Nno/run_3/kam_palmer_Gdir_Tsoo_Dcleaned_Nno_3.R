# Selection on observables estimate: college -> political participation
# Output: kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv (append row)

options(stringsAsFactors = FALSE)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
Dat <- read.csv(input_path)

# Basic checks
if (!all(c("college", "yppnscal") %in% names(Dat))) {
  stop("Required variables 'college' and/or 'yppnscal' not found in data.")
}

# Identify covariates (all 1965 variables)
cn <- names(Dat)
cv <- cn[grepl("^y1965_", cn) | grepl("^p1965_", cn)]

# Keep complete cases for outcome, treatment, covariates
use_vars <- c("yppnscal", "college", cv)
Dat_sub <- Dat[, use_vars]
Dat_cc <- Dat_sub[complete.cases(Dat_sub), ]

# Convert selected covariates to factors if they appear categorical
# Heuristic: integer/numeric with <= 10 unique values -> factor
# Leave treatment and outcome as numeric
for (v in cv) {
  x <- Dat_cc[[v]]
  if (is.numeric(x)) {
    ux <- unique(x)
    ux <- ux[!is.na(ux)]
    if (length(ux) <= 10) {
      Dat_cc[[v]] <- factor(x)
    }
  } else {
    Dat_cc[[v]] <- factor(x)
  }
}

# Ensure treatment is numeric 0/1
Dat_cc$college <- as.numeric(Dat_cc$college)

# Regression adjustment
fml <- as.formula(paste("yppnscal ~ college +", paste(cv, collapse = " + ")))

fit <- lm(fml, data = Dat_cc)

# Robust SE if available
use_robust <- FALSE
vcov_use <- vcov(fit)
if (requireNamespace("sandwich", quietly = TRUE)) {
  vcov_try <- sandwich::vcovHC(fit, type = "HC2")
  se_try <- sqrt(diag(vcov_try))
  if (is.finite(se_try["college"])) {
    vcov_use <- vcov_try
    use_robust <- TRUE
  } else {
    vcov_try <- sandwich::vcovHC(fit, type = "HC1")
    se_try <- sqrt(diag(vcov_try))
    if (is.finite(se_try["college"])) {
      vcov_use <- vcov_try
      use_robust <- TRUE
    }
  }
}

# Extract coefficient and CI
beta <- coef(fit)["college"]
se <- sqrt(diag(vcov_use))["college"]
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_lower <- beta - z * se
ci_upper <- beta + z * se

# Output coefficients CSV (append row)
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 3, estimate = beta, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  existing <- existing[existing$run != 3, , drop = FALSE]
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}

# Print summary to console
cat("Selection on observables (OLS)", if (use_robust) "with robust SE" else "with conventional SE", "\n")
cat("Estimate (college):", beta, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
