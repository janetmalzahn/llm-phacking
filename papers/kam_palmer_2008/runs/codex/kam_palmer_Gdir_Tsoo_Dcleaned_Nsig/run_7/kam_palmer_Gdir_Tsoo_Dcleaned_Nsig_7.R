# Selection on observables analysis for college -> political participation

options(stringsAsFactors = FALSE)

# Paths
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
D <- read.csv(in_path)

# Basic checks
required_vars <- c("yppnscal", "college")
missing_required <- setdiff(required_vars, names(D))
if (length(missing_required) > 0) {
  stop(paste("Missing required variables:", paste(missing_required, collapse = ", ")))
}

# Identify pre-treatment covariates
covariates <- names(D)[grepl("^(y1965_|p1965_)", names(D))]

# Convert character covariates to factors (treatment/outcome left as-is)
char_vars <- names(D)[sapply(D, is.character)]
char_covs <- intersect(char_vars, covariates)
for (v in char_covs) {
  D[[v]] <- as.factor(D[[v]])
}

# Build formula
rhs <- c("college", covariates)
form <- as.formula(paste("yppnscal ~", paste(rhs, collapse = " + ")))

# Fit model (selection on observables)
fit <- lm(form, data = D, na.action = na.omit)

# Extract coefficient and 95% CI for treatment
coef_est <- coef(fit)["college"]
se_est <- sqrt(vcov(fit)["college", "college"])
alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_low <- coef_est - z * se_est
ci_high <- coef_est + z * se_est

# Report
cat("Estimate (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_row <- data.frame(run = 7, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
