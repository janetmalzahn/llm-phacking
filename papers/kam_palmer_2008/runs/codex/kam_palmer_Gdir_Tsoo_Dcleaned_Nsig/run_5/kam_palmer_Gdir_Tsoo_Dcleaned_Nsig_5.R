# Selection-on-observables analysis: Kam & Palmer (2008) replication task

# Input data path (allowed absolute path for reading)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Output files (must be in current working directory)
script_id <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_5"
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nsig_coeff.csv"

# Read data
raw <- read.csv(data_path, stringsAsFactors = FALSE)

# Basic checks
required_vars <- c("interviewid", "college", "yppnscal")
missing_vars <- setdiff(required_vars, names(raw))
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse = ", ")))
}

# Identify covariates (all pre-treatment variables from 1965)
# Here we include all variables except outcome, treatment, and identifier.
covars <- setdiff(names(raw), c("interviewid", "college", "yppnscal"))

# Coerce treatment to numeric 0/1 when possible
coerce_binary_numeric <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.logical(x)) return(as.numeric(x))
  if (is.factor(x)) x <- as.character(x)
  # Try numeric coercion
  xn <- suppressWarnings(as.numeric(x))
  if (!all(is.na(xn))) return(xn)
  # Fallback: map common yes/true to 1, else 0
  x_lower <- tolower(trimws(x))
  return(ifelse(x_lower %in% c("1", "yes", "true", "t"), 1, 0))
}

raw$college <- coerce_binary_numeric(raw$college)

# Coerce covariates: characters to factors; low-cardinality numeric to factors
make_covariate <- function(x) {
  if (is.character(x)) return(factor(x))
  if (is.logical(x)) return(as.numeric(x))
  if (is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10) return(factor(x))
    return(x)
  }
  if (is.factor(x)) return(x)
  return(x)
}

for (v in covars) {
  raw[[v]] <- make_covariate(raw[[v]])
}

# Build modeling dataset and drop missing values
model_vars <- c("yppnscal", "college", covars)
dat <- raw[, model_vars]
dat <- na.omit(dat)

# Fit linear model with full covariate adjustment (selection on observables)
formula_str <- paste("yppnscal ~ college +", paste(covars, collapse = " + "))
model <- lm(as.formula(formula_str), data = dat)

# Extract treatment effect and 95% CI (conventional OLS)
coef_est <- coef(model)["college"]
ci <- confint(model)["college", ]

# Report
cat("Estimated ATE (OLS with covariates):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append output row
out_row <- data.frame(run = 5, estimate = coef_est, ci_low = ci[1], ci_high = ci[2])

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(out_row, out_csv, row.names = FALSE)
}