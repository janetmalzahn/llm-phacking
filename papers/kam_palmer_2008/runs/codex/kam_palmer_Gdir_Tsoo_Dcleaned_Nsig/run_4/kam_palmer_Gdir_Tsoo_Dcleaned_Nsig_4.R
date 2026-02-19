options(stringsAsFactors = FALSE)

# Input data (allowed absolute path); outputs must be written in working directory.
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"
dat <- read.csv(data_path)

outcome <- "yppnscal"
treat <- "college"

# Covariates: all 1965 youth and parent variables
covars <- grep("^(y1965_|p1965_)", names(dat), value = TRUE)
# Ensure we do not accidentally include outcome or treatment
covars <- setdiff(covars, c(outcome, treat))

# Coerce character covariates to factors for modeling
for (v in covars) {
  if (is.character(dat[[v]])) {
    dat[[v]] <- as.factor(dat[[v]])
  }
}

# Build formula and fit selection-on-observables regression
fml <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))

model_dat <- dat[, c(outcome, treat, covars)]
model_dat <- na.omit(model_dat)

fit <- lm(fml, data = model_dat)

coef_est <- coef(fit)[treat]
ci <- confint(fit, level = 0.95)[treat, ]

# Print target coefficient and CI to console
cat("Treatment effect (college):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV in working directory
out_row <- data.frame(
  run = 4,
  estimate = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
