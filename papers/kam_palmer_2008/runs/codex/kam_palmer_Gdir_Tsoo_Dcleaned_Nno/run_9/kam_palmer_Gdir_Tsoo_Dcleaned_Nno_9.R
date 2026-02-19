# Auto-generated analysis script for run 9

# Load data
in_path <- "../../../../data/political_socialisation_data.csv"

if (!file.exists(in_path)) {
  stop("Input data not found at: ", in_path)
}

df <- read.csv(in_path, stringsAsFactors = FALSE)

# Identify outcome, treatment, covariates
outcome <- "yppnscal"
treat <- "college"

covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Prepare covariates: convert low-cardinality integer-like numerics to factors
for (v in covariates) {
  x <- df[[v]]
  if (is.character(x)) {
    df[[v]] <- as.factor(x)
  } else if (is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    # treat as categorical if few distinct values and all are integers
    if (length(ux) > 0 && length(ux) <= 5 && all(abs(ux - round(ux)) < 1e-8)) {
      df[[v]] <- as.factor(x)
    }
  }
}

# Build formula
fml <- as.formula(
  paste(outcome, "~", treat, "+", paste(covariates, collapse = " + "))
)

# Complete cases
vars_needed <- c(outcome, treat, covariates)
cc <- complete.cases(df[, vars_needed])

df_cc <- df[cc, ]

# Fit model
model <- lm(fml, data = df_cc)

# Robust SEs if available
use_robust <- FALSE
if (requireNamespace("sandwich", quietly = TRUE)) {
  V <- sandwich::vcovHC(model, type = "HC1")
  se <- sqrt(diag(V))
  use_robust <- TRUE
} else {
  se <- sqrt(diag(vcov(model)))
}

coefs <- coef(model)

if (!(treat %in% names(coefs))) {
  stop("Treatment variable not found in model coefficients.")
}

est <- coefs[[treat]]
se_t <- se[[treat]]

# 95% CI (normal approximation)
crit <- 1.96
lwr <- est - crit * se_t
upr <- est + crit * se_t

# Report to console
cat("Model fitted with", if (use_robust) "robust" else "classical", "SEs\n")
cat("Estimate (college):", est, "\n")
cat("95% CI:", lwr, ",", upr, "\n")

# Append results to CSV
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nno_coeff.csv"
row_out <- data.frame(
  run = 9,
  estimate = est,
  ci_lower = lwr,
  ci_upper = upr
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  # Append row
  out_all <- rbind(existing, row_out)
} else {
  out_all <- row_out
}

write.csv(out_all, out_csv, row.names = FALSE)

