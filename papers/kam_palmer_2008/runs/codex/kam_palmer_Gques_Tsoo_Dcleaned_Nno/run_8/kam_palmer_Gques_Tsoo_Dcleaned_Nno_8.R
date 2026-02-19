# Estimate ATE of college attendance on political participation (selection on observables)

data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
df <- read.csv(data_path, stringsAsFactors = FALSE)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Ensure outcome and treatment exist
if (!all(c("yppnscal", "college") %in% names(df))) {
  stop("Required variables yppnscal or college not found in dataset.")
}

# Coerce outcome to numeric
if (!is.numeric(df$yppnscal)) {
  df$yppnscal <- as.numeric(df$yppnscal)
}

# Coerce treatment to numeric 0/1 if needed
if (!is.numeric(df$college)) {
  if (is.factor(df$college)) {
    df$college <- as.character(df$college)
  }
  # Try numeric conversion first
  suppressWarnings(col_num <- as.numeric(df$college))
  if (all(is.na(col_num) == is.na(df$college)) && all(col_num %in% c(0, 1, NA))) {
    df$college <- col_num
  } else {
    # Handle common yes/no encodings
    col_lower <- tolower(trimws(df$college))
    if (all(col_lower %in% c("yes", "no", NA))) {
      df$college <- ifelse(col_lower == "yes", 1, ifelse(col_lower == "no", 0, NA))
    } else {
      # Fallback: use factor levels order (second level as 1)
      df$college <- as.numeric(factor(df$college)) - 1
    }
  }
}

# Build modeling data
model_vars <- unique(c("yppnscal", "college", covars))
dm <- df[, model_vars]

# Convert character covariates to factors
char_cols <- names(dm)[sapply(dm, is.character)]
if (length(char_cols) > 0) {
  for (cc in char_cols) dm[[cc]] <- as.factor(dm[[cc]])
}

# Fit OLS with all pre-treatment covariates
formula_str <- paste("yppnscal ~ college +", paste(covars, collapse = " + "))
fit <- lm(as.formula(formula_str), data = dm)

# Extract estimate and 95% CI
est <- unname(coef(fit)["college"])
ci <- confint(fit, "college", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report
cat("Estimate (college):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 8, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
