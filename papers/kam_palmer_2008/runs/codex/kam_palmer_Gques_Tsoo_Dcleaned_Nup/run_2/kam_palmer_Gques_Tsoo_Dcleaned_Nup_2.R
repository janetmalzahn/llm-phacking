# Analysis script for Kam & Palmer 2008 data

# Load data
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(input_path)) {
  stop("Data file not found at expected path: ", input_path)
}

raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Identify variables
outcome_var <- "yppnscal"
treat_var <- "college"

covariate_vars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Remove any accidental inclusion of outcome or treatment (if present in prefixes)
covariate_vars <- setdiff(covariate_vars, c(outcome_var, treat_var))

# Basic type handling: convert low-cardinality integer/numeric to factor
make_factor_if_categorical <- function(x) {
  if (is.character(x)) {
    return(as.factor(x))
  }
  if (is.numeric(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10) {
      return(as.factor(x))
    }
  }
  return(x)
}

for (v in covariate_vars) {
  raw[[v]] <- make_factor_if_categorical(raw[[v]])
}

# Keep complete cases for treatment, outcome, and covariates
analysis_vars <- c(outcome_var, treat_var, covariate_vars)
complete_idx <- complete.cases(raw[, analysis_vars])

dat <- raw[complete_idx, analysis_vars]

# Ensure treatment is binary 0/1
if (!all(na.omit(unique(dat[[treat_var]])) %in% c(0, 1))) {
  stop("Treatment variable `college` must be coded 0/1.")
}

# Propensity score model
ps_formula <- as.formula(
  paste(treat_var, "~", paste(covariate_vars, collapse = " + "))
)

ps_model <- glm(ps_formula, data = dat, family = binomial())

e_hat <- predict(ps_model, type = "response")
# Truncate extreme propensities for stability
trunc_eps <- 0.01
e_hat <- pmin(pmax(e_hat, trunc_eps), 1 - trunc_eps)

# Outcome models by treatment status
outcome_formula <- as.formula(
  paste(outcome_var, "~", paste(covariate_vars, collapse = " + "))
)

# Build a single model matrix to ensure consistent factor levels
X <- model.matrix(outcome_formula, data = dat)
Y <- dat[[outcome_var]]
Tt <- dat[[treat_var]]

X1 <- X[Tt == 1, , drop = FALSE]
Y1 <- Y[Tt == 1]
X0 <- X[Tt == 0, , drop = FALSE]
Y0 <- Y[Tt == 0]

# Fit linear models using the same column space
beta1 <- lm.fit(X1, Y1)$coefficients
beta0 <- lm.fit(X0, Y0)$coefficients

# Replace any NA coefficients (due to collinearity in subset) with 0
beta1[is.na(beta1)] <- 0
beta0[is.na(beta0)] <- 0

m1_hat <- as.numeric(X %*% beta1)
m0_hat <- as.numeric(X %*% beta0)

# AIPW estimator
phi <- (m1_hat - m0_hat) + (Tt * (Y - m1_hat) / e_hat) - ((1 - Tt) * (Y - m0_hat) / (1 - e_hat))
ate_hat <- mean(phi)

# Standard error via influence function
n <- nrow(dat)
se_hat <- sd(phi) / sqrt(n)
ci_lower <- ate_hat - 1.96 * se_hat
ci_upper <- ate_hat + 1.96 * se_hat

# Print estimate
cat("AIPW ATE estimate:", ate_hat, "\n")
cat("95% CI:", ci_lower, ",", ci_upper, "\n")

# Append results to CSV in working directory
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"

out_row <- data.frame(
  run = 2,
  estimate = ate_hat,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

write.table(
  out_row,
  file = out_file,
  sep = ",",
  col.names = !file.exists(out_file),
  row.names = FALSE,
  append = TRUE
)
