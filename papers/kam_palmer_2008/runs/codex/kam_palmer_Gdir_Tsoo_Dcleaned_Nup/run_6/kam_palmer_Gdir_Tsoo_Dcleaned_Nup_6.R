# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_6.R
# Selection on observables estimate of college attendance on political participation

options(stringsAsFactors = FALSE)

# Input data (allowed absolute path)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
ps <- read.csv(data_path, stringsAsFactors = FALSE)

outcome_var <- "yppnscal"
treat_var <- "college"

# Covariates: all 1965 youth and parent variables
covariate_vars <- names(ps)[grepl("^(y1965_|p1965_)", names(ps))]

# Keep only needed columns
df <- ps[, c(outcome_var, treat_var, covariate_vars)]

# Coerce treatment to numeric 0/1 if needed
if (!is.numeric(df[[treat_var]])) {
  df[[treat_var]] <- as.numeric(df[[treat_var]])
}

# Convert categorical/ordinal variables to factors (heuristic: <= 10 unique values)
for (v in covariate_vars) {
  x <- df[[v]]
  if (is.character(x) || is.logical(x)) {
    df[[v]] <- factor(x)
  } else if (is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10) {
      df[[v]] <- factor(x)
    }
  }
}

# Complete-case analysis on all model variables
cc <- complete.cases(df)
df_cc <- df[cc, ]

# Model formula
formula_str <- paste(outcome_var, "~", treat_var, "+", paste(covariate_vars, collapse = " + "))
model_formula <- as.formula(formula_str)

fit <- lm(model_formula, data = df_cc)

# Drop aliased columns (collinearity) for robust SEs
coef_all <- coef(fit)
keep <- !is.na(coef_all)
if (!keep[treat_var]) {
  stop("Treatment coefficient is aliased; cannot estimate ATE.")
}

X <- model.matrix(fit)[, keep, drop = FALSE]
e <- residuals(fit)
h <- hatvalues(fit)

# Avoid division by zero for any h == 1
adj <- 1 - h
adj[adj == 0] <- 1e-8

meat <- t(X) %*% diag((e / adj)^2) %*% X
bread <- qr.solve(t(X) %*% X)
vcov_hc3 <- bread %*% meat %*% bread
se_hc3 <- sqrt(diag(vcov_hc3))

coef_est <- coef_all[treat_var]
se_est <- se_hc3[names(coef_all[keep]) == treat_var]

ci_lower <- coef_est - 1.96 * se_est
ci_upper <- coef_est + 1.96 * se_est

# Output summary to console
cat("N (complete cases):", nrow(df_cc), "\n")
cat("ATE (college):", coef_est, "\n")
cat("HC3 SE:", se_est, "\n")
cat("95% CI:", ci_lower, ",", ci_upper, "\n")

# Append results to CSV in current working directory
out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(run = 6, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  existing <- existing[existing$run != 6, ]
  out <- rbind(existing, new_row)
  write.csv(out, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
