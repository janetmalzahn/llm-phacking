# Kam & Palmer (2008) - Selection on Observables Analysis
# Prompt ID: kam_palmer_Gdir_Tsoo_Dcleaned_Nup | Run: 1

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(input_path)) {
  stop(paste("Input data not found at", input_path))
}

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Key variables
outcome_var <- "yppnscal"
treat_var <- "college"

if (!(outcome_var %in% names(df))) stop("Outcome variable yppnscal not found in data.")
if (!(treat_var %in% names(df))) stop("Treatment variable college not found in data.")

# Covariates: all pre-treatment 1965 variables
covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Keep only needed variables
analysis_df <- df[, c(outcome_var, treat_var, covariates)]

# Helper: detect integer-like
is_integer_like <- function(x) {
  if (!is.numeric(x)) return(FALSE)
  all(is.na(x) | abs(x - round(x)) < .Machine$double.eps^0.5)
}

# Convert low-cardinality numeric variables to factors (categorical)
# (skip outcome and treatment)
make_factor_if_low_card <- function(x, var_name) {
  if (var_name %in% c(outcome_var, treat_var)) return(x)
  if (is.character(x)) return(factor(x))
  if (is_integer_like(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) > 0 && length(ux) <= 10) return(factor(x))
  }
  return(x)
}

analysis_df <- as.data.frame(mapply(make_factor_if_low_card, analysis_df, names(analysis_df),
                                    SIMPLIFY = FALSE))

# Missing data handling
# - For factors: add "Missing" level
# - For numeric: median impute and add missing indicator
add_missing_indicators <- function(data) {
  out <- data
  for (v in names(out)) {
    x <- out[[v]]
    if (is.factor(x)) {
      if (any(is.na(x))) {
        levels(x) <- c(levels(x), "Missing")
        x[is.na(x)] <- "Missing"
      }
      out[[v]] <- x
    } else if (is.numeric(x)) {
      if (any(is.na(x))) {
        miss_name <- paste0(v, "_missing")
        out[[miss_name]] <- as.integer(is.na(x))
        med <- median(x, na.rm = TRUE)
        x[is.na(x)] <- med
      }
      out[[v]] <- x
    }
  }
  out
}

analysis_df <- add_missing_indicators(analysis_df)

# Drop observations with missing outcome or treatment
analysis_df <- analysis_df[!is.na(analysis_df[[outcome_var]]) & !is.na(analysis_df[[treat_var]]), ]

# Fit OLS with all covariates (selection on observables)
formula_str <- paste(outcome_var, "~", treat_var, "+", paste(setdiff(names(analysis_df), c(outcome_var, treat_var)), collapse = " + "))
model <- lm(as.formula(formula_str), data = analysis_df)

# Robust (HC2) standard errors
se_type <- "HC2"
if (requireNamespace("sandwich", quietly = TRUE)) {
  V_hc2 <- sandwich::vcovHC(model, type = "HC2")
  vc_diag_tmp <- diag(V_hc2)
  names(vc_diag_tmp) <- colnames(V_hc2)
  if (is.nan(vc_diag_tmp[treat_var]) || is.na(vc_diag_tmp[treat_var]) || is.infinite(vc_diag_tmp[treat_var])) {
    # Fallback for numerical instability (hat values near 1)
    V_hc2 <- sandwich::vcovHC(model, type = "HC1")
    se_type <- "HC1"
  }
} else {
  X <- model.matrix(model)
  u <- resid(model)
  h <- hatvalues(model)

  # HC2 weights: u^2 / (1 - h)
  omega <- (u^2) / (1 - h)
  XtX <- t(X) %*% X

  ginv_fallback <- function(A, tol = 1e-7) {
    s <- svd(A)
    d <- s$d
    d_inv <- ifelse(d > tol * max(d), 1 / d, 0)
    s$v %*% diag(d_inv) %*% t(s$u)
  }

  XtX_inv <- tryCatch(
    qr.solve(XtX, tol = 1e-7),
    error = function(e) {
      if (requireNamespace("MASS", quietly = TRUE)) {
        MASS::ginv(XtX)
      } else {
        ginv_fallback(XtX, tol = 1e-7)
      }
    }
  )
  V_hc2 <- XtX_inv %*% (t(X) %*% (X * omega)) %*% XtX_inv
}

# Extract coefficient and 95% CI (normal approximation)
coef_est <- coef(model)[treat_var]
vc_diag <- diag(V_hc2)
names(vc_diag) <- colnames(V_hc2)
se_hc2 <- sqrt(vc_diag[treat_var])

alpha <- 0.05
z <- qnorm(1 - alpha/2)
ci_lower <- coef_est - z * se_hc2
ci_upper <- coef_est + z * se_hc2

# Report
cat("Estimated ATE (college):", coef_est, "\n")
cat(paste0("95% CI (", se_type, "): [ ", ci_lower, " , ", ci_upper, " ]\n"))

# Append results to CSV
out_row <- data.frame(run = 1, estimate = coef_est, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  # Avoid duplicate run entries
  existing <- existing[existing$run != 1, , drop = FALSE]
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Save script execution info
cat("Results appended to", out_file, "\n")
