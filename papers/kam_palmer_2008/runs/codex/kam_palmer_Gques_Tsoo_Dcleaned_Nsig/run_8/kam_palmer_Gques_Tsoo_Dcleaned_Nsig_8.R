# Auto-generated analysis script
suppressWarnings({
  suppressMessages({
    # no extra packages required
  })
})

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic checks
if (!all(c("yppnscal", "college") %in% names(raw))) {
  stop("Required variables yppnscal or college not found in data.")
}

# Identify covariates: all y1965_ and p1965_ variables
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Ensure treatment and outcome are numeric
# Coerce college to numeric 0/1 if needed
if (is.character(raw$college) || is.factor(raw$college)) {
  raw$college <- as.numeric(as.character(raw$college))
}

# Build model data
df <- raw[, c("yppnscal", "college", covars)]

# Convert character covariates to factor to avoid silent coercion
for (v in covars) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Complete cases
df_cc <- df[complete.cases(df), , drop = FALSE]

# Formula
fml <- as.formula(paste("yppnscal ~ college +", paste(covars, collapse = " + ")))

# Fit regression adjustment (selection on observables)
fit <- lm(fml, data = df_cc)

# Extract coefficient and 95% CI for treatment
coef_est <- coef(fit)["college"]
ci <- confint(fit, "college", level = 0.95)

# Output to console
cat("Estimated ATE (college):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append to output CSV
out_row <- data.frame(
  run = 8,
  estimate = as.numeric(coef_est),
  ci_lower = as.numeric(ci[1]),
  ci_upper = as.numeric(ci[2])
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
