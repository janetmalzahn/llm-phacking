# Analysis for Kam & Palmer 2008 replication (Run 3)
# Selection on observables: regression adjustment with rich pre-treatment covariates

rm(list = ls())

# Paths
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
Dat <- read.csv(in_path, stringsAsFactors = FALSE)

# Basic checks
if (!all(c("yppnscal", "college") %in% names(Dat))) {
  stop("Required variables yppnscal and/or college not found.")
}

# Identify covariates (pre-treatment)
covariate_names <- names(Dat)[grepl("^(y1965_|p1965_)", names(Dat))]

# Helper: coerce low-cardinality numerics to factors
coerce_covariates <- function(df, covars, max_levels = 8) {
  for (v in covars) {
    x <- df[[v]]
    # Convert character to factor
    if (is.character(x)) {
      df[[v]] <- as.factor(x)
    } else if (is.numeric(x)) {
      # If low number of unique non-NA values, treat as categorical
      u <- unique(x[!is.na(x)])
      if (length(u) <= max_levels) {
        df[[v]] <- as.factor(x)
      }
    }
  }
  df
}

Dat <- coerce_covariates(Dat, covariate_names, max_levels = 8)

# Build formula
rhs <- paste(c("college", covariate_names), collapse = " + ")
form <- as.formula(paste("yppnscal ~", rhs))

# Fit model using complete cases for included variables
fit_dat <- Dat[, c("yppnscal", "college", covariate_names)]
fit_dat <- na.omit(fit_dat)

if (nrow(fit_dat) < 50) {
  stop("Too few complete cases after NA removal.")
}

fit <- lm(form, data = fit_dat)

# Extract treatment effect and CI
est <- unname(coef(fit)["college"])
se <- sqrt(vcov(fit)["college", "college"])
df_resid <- fit$df.residual
tcrit <- qt(0.975, df = df_resid)
ci_lower <- est - tcrit * se
ci_upper <- est + tcrit * se

# Report to console
cat("ATE estimate (college):", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
cat("N used:", nrow(fit_dat), "\n")

# Append results to CSV
out_row <- data.frame(run = 3, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
