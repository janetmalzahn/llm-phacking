# Selection on observables analysis for Kam & Palmer (2008)

# Read data
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
df <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Convert likely categorical covariates to factors (heuristic)
for (v in covars) {
  if (is.numeric(df[[v]])) {
    u <- unique(df[[v]])
    u <- u[!is.na(u)]
    if (length(u) > 1 && length(u) <= 10) {
      df[[v]] <- factor(df[[v]])
    }
  } else if (is.character(df[[v]])) {
    df[[v]] <- factor(df[[v]])
  }
}

# Keep complete cases for outcome, treatment, covariates
keep_vars <- c("yppnscal", "college", covars)
cc <- complete.cases(df[, keep_vars])
d <- df[cc, keep_vars]

# Ensure treatment is numeric 0/1
if (is.factor(d$college) || is.character(d$college)) {
  d$college <- as.numeric(as.character(d$college))
}

# Fit OLS with covariate adjustment
form <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
model <- lm(form, data = d)

# Robust SEs if available, else classical
use_robust <- FALSE
se <- NA
if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  vc <- sandwich::vcovHC(model, type = "HC2")
  ct <- lmtest::coeftest(model, vcov. = vc)
  if ("college" %in% rownames(ct)) {
    est <- ct["college", "Estimate"]
    se <- ct["college", "Std. Error"]
    if (is.finite(se)) {
      use_robust <- TRUE
    }
  }
}
if (!use_robust) {
  summ <- summary(model)
  est <- summ$coefficients["college", "Estimate"]
  se <- summ$coefficients["college", "Std. Error"]
}

# 95% CI
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_low <- est - z * se
ci_high <- est + z * se

# Output
out_row <- data.frame(run = 6, estimate = est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  existing <- existing[existing$run != 6, , drop = FALSE]
  updated <- rbind(existing, out_row)
  write.csv(updated, out_file, row.names = FALSE)
}

# Print key results
cat("Estimate (college):", est, "\n")
cat("CI:", ci_low, ci_high, "\n")
cat("Robust SE used:", use_robust, "\n")
