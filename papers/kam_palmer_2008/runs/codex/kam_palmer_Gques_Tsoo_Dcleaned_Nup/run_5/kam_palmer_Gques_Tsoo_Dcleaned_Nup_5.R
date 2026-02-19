# kam_palmer_Gques_Tsoo_Dcleaned_Nup_5.R

# Selection on observables: regression adjustment with rich 1965 covariates

# Load packages
suppressPackageStartupMessages({
  library(sandwich)
  library(lmtest)
})

# Read data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

d <- read.csv(input_path)

# Identify covariates (all 1965 variables)
all_covars <- grep("^(y1965_|p1965_)", names(d), value = TRUE)

# Convert selected categorical covariates to factors
factor_vars <- c(
  "y1965_Gen", "y1965_Race",
  "p1965_Gen", "p1965_Race",
  "p1965_Employ", "p1965_OwnHome",
  "p1965_EducHH", "p1965_EducW",
  "p1965_FInc", "p1965_HHInc"
)

factor_vars <- intersect(factor_vars, names(d))
for (v in factor_vars) {
  d[[v]] <- factor(d[[v]])
}

# Build formula
form <- as.formula(
  paste("yppnscal ~ college +", paste(all_covars, collapse = " + "))
)

# Fit regression with listwise deletion
fit <- lm(form, data = d)

# Robust (HC2) standard errors
vc <- vcovHC(fit, type = "HC2")
se <- sqrt(diag(vc))

# Extract treatment effect
est <- coef(fit)["college"]
se_est <- se["college"]

# 95% CI using normal approximation
crit <- 1.96
ci_low <- est - crit * se_est
ci_high <- est + crit * se_est

# Report to console
cat(sprintf("ATE (college -> yppnscal): %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to CSV
out_row <- data.frame(
  run = 5,
  estimate = est,
  conf_low = ci_low,
  conf_high = ci_high
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}