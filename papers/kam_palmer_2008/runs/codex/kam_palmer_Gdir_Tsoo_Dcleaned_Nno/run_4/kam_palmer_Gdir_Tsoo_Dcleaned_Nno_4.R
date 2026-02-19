# Selection-on-observables estimate for college -> political participation

input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path)

# Identify covariates: all 1965 youth and parent variables
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Ensure outcome/treatment are present
if (!("yppnscal" %in% names(df))) stop("yppnscal not found")
if (!("college" %in% names(df))) stop("college not found")

# Convert character and logical covariates to factors
for (v in covars) {
  if (is.character(df[[v]]) || is.logical(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Model: selection on observables (OLS with covariates)
form <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))
fit <- lm(form, data = df)

use_robust <- FALSE
if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  use_robust <- TRUE
  vc <- sandwich::vcovHC(fit, type = "HC1")
  se <- sqrt(diag(vc))
} else {
  vc <- vcov(fit)
  se <- summary(fit)$coefficients[, "Std. Error"]
}

est <- unname(coef(fit)["college"])
se_college <- unname(se["college"])

alpha <- 0.05
if (use_robust) {
  crit <- qnorm(1 - alpha / 2)
} else {
  crit <- qt(1 - alpha / 2, df = fit$df.residual)
}

ci_low <- est - crit * se_college
ci_high <- est + crit * se_college

cat("Estimated ATE (college):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 4, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  out <- rbind(existing, new_row)
} else {
  out <- new_row
}

write.csv(out, out_file, row.names = FALSE)
