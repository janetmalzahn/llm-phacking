# Selection on observables: college -> political participation

# Input data (absolute path allowed for input files)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
raw <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify covariates
covariates <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Keep needed columns
keep_cols <- unique(c("yppnscal", "college", covariates))
keep_cols <- keep_cols[keep_cols %in% names(raw)]

# Subset
x <- raw[, keep_cols]

# Coerce outcome and treatment to numeric
x$yppnscal <- suppressWarnings(as.numeric(x$yppnscal))
x$college <- suppressWarnings(as.numeric(x$college))

# Coerce character covariates to factors
for (nm in covariates) {
  if (nm %in% names(x)) {
    if (is.character(x[[nm]])) {
      x[[nm]] <- as.factor(x[[nm]])
    } else if (is.logical(x[[nm]])) {
      x[[nm]] <- as.integer(x[[nm]])
    }
  }
}

# Drop rows with missing in outcome, treatment, or covariates
complete_idx <- complete.cases(x)
analysis <- x[complete_idx, , drop = FALSE]

# Ensure there is variation in treatment
if (length(unique(analysis$college)) < 2) {
  stop("Treatment variable has no variation after filtering.")
}

# Build formula
rhs <- paste(c("college", covariates), collapse = " + ")
form <- as.formula(paste("yppnscal ~", rhs))

# Fit linear regression adjustment
model <- lm(form, data = analysis)

# Extract coefficient and 95% CI
coef_est <- unname(coef(model)["college"])
ci <- confint(model)["college", ]

# Report
cat("ATE (college) estimate:", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")
cat("N used:", nrow(analysis), "\n")

# Append results to CSV
out_row <- data.frame(
  run = 9,
  coef = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
} else {
  combined <- out_row
}

write.csv(combined, out_file, row.names = FALSE)