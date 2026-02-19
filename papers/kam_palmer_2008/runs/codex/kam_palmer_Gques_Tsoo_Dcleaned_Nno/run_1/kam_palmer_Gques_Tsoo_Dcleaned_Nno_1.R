# Selection on observables estimate of college effect on political participation
# Prompt ID: kam_palmer_Gques_Tsoo_Dcleaned_Nno | Run: 1

input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify covariates from 1965 waves
covariates <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Ensure treatment is numeric 0/1
if (!is.numeric(df$college)) {
  if (is.logical(df$college)) {
    df$college <- as.numeric(df$college)
  } else {
    # Map common encodings to 0/1; fall back to numeric conversion if possible
    vals <- unique(df$college)
    if (all(vals %in% c("Yes", "No"))) {
      df$college <- ifelse(df$college == "Yes", 1, 0)
    } else if (all(vals %in% c("Y", "N"))) {
      df$college <- ifelse(df$college == "Y", 1, 0)
    } else {
      df$college <- suppressWarnings(as.numeric(df$college))
    }
  }
}

# Convert character covariates to factors for categorical handling
for (v in covariates) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  }
}

# Regression adjustment (selection on observables)
formula_str <- paste("yppnscal ~ college +", paste(covariates, collapse = " + "))
model <- lm(as.formula(formula_str), data = df)

# Extract coefficient and 95% CI for college
coef_est <- coef(model)["college"]
ci <- suppressMessages(confint(model, "college", level = 0.95))

# Output coefficient to console
print(coef_est)
print(ci)

# Append to results CSV
out_row <- data.frame(run = 1, estimate = coef_est, conf_low = ci[1], conf_high = ci[2])

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  write.csv(rbind(existing, out_row), out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}