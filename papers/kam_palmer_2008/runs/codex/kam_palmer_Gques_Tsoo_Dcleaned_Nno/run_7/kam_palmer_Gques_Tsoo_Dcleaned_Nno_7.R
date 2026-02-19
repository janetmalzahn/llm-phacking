# Selection on observables: college attendance -> political participation
options(stringsAsFactors = FALSE)

# Input data
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read
raw <- read.csv(in_path)

# Identify covariates (all 1965 youth and parent variables)
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Build analysis frame
analysis_vars <- c("yppnscal", "college", covars)

dat <- raw[, analysis_vars]

# Ensure numeric treatment
if (!is.numeric(dat$college)) dat$college <- as.numeric(dat$college)

# Fit OLS with selection on observables
model <- lm(yppnscal ~ college + ., data = dat, na.action = na.omit)

# Extract estimate and 95% CI
coef_est <- unname(coef(model)["college"])
ci <- confint(model, "college", level = 0.95)
ci_lower <- unname(ci[1])
ci_upper <- unname(ci[2])

# Report
cat("ATE (college):", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append to output CSV in current working directory
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"

new_row <- data.frame(
  run = 7,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  out <- rbind(existing, new_row)
} else {
  out <- new_row
}

write.csv(out, out_file, row.names = FALSE)
