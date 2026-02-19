# Selection on observables analysis for college attendance and political participation

# Read data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Define outcome, treatment, and covariates
outcome <- "yppnscal"
treatment <- "college"

covariates <- setdiff(names(raw), c("interviewid", outcome, treatment))

# Keep only needed columns
keep_vars <- c(outcome, treatment, covariates)
dat <- raw[, keep_vars]

# Convert selected categorical covariates to factors
factor_vars <- intersect(c(
  "y1965_Gen", "y1965_Race", "y1965_Phone",
  "p1965_Gen", "p1965_Race", "p1965_Employ", "p1965_OwnHome"
), names(dat))

for (v in factor_vars) {
  dat[[v]] <- as.factor(dat[[v]])
}

# Complete-case analysis
cc <- complete.cases(dat)
dat_cc <- dat[cc, ]

# Fit selection-on-observables model
form <- as.formula(paste(outcome, "~", treatment, "+", paste(covariates, collapse = " + ")))
fit <- lm(form, data = dat_cc)

# Extract estimate and 95% CI for treatment effect
est <- coef(fit)[treatment]
ci <- confint(fit, level = 0.95)[treatment, ]

# Report in console
cat("Estimated ATE (college):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_row <- data.frame(
  run = 2,
  estimate = as.numeric(est),
  ci_lower = as.numeric(ci[1]),
  ci_upper = as.numeric(ci[2])
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
write.table(
  out_row,
  file = out_file,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_file),
  append = file.exists(out_file)
)
