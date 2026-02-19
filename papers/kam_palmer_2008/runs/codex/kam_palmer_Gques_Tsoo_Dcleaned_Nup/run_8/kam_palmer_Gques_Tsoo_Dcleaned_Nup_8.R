# kam_palmer_Gques_Tsoo_Dcleaned_Nup_8.R
# Selection on observables (AIPW) estimate of college attendance on political participation

rm(list = ls())

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
Dat <- read.csv(input_path, stringsAsFactors = FALSE)

# Required variables
outcome_var <- "yppnscal"
treat_var <- "college"
id_var <- "interviewid"

# Identify covariates (all 1965 youth/parent variables)
all_vars <- names(Dat)
exclude_vars <- c(outcome_var, treat_var, id_var)
covars <- setdiff(all_vars, exclude_vars)

# Coerce variable types
for (v in covars) {
  x <- Dat[[v]]
  if (is.character(x)) {
    Dat[[v]] <- as.factor(x)
  } else if (is.numeric(x)) {
    # treat small integer-valued scales as factors
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10 && all(abs(ux - round(ux)) < 1e-8)) {
      Dat[[v]] <- as.factor(x)
    } else {
      Dat[[v]] <- x
    }
  } else {
    Dat[[v]] <- x
  }
}

# Ensure treatment is binary numeric (0/1)
if (is.factor(Dat[[treat_var]])) {
  # assume 0/1 levels or no/yes
  Dat[[treat_var]] <- as.numeric(as.character(Dat[[treat_var]]))
}
Dat[[treat_var]] <- as.numeric(Dat[[treat_var]])

# Outcome numeric
Dat[[outcome_var]] <- as.numeric(Dat[[outcome_var]])

# Complete cases
keep <- complete.cases(Dat[, c(outcome_var, treat_var, covars)])
D <- Dat[keep, ]

# Formula for covariates
covar_formula <- paste(covars, collapse = " + ")

# Propensity score model
ps_formula <- as.formula(paste(treat_var, "~", covar_formula))
ps_model <- glm(ps_formula, data = D, family = binomial())
ps <- as.numeric(predict(ps_model, type = "response"))

# Trim extreme propensity scores to stabilize
eps <- 0.01
ps <- pmin(pmax(ps, eps), 1 - eps)

# Outcome models by treatment status using a common design matrix
X <- model.matrix(as.formula(paste("~", covar_formula)), data = D)

T <- D[[treat_var]]
Y <- D[[outcome_var]]

X1 <- X[T == 1, , drop = FALSE]
Y1 <- Y[T == 1]
X0 <- X[T == 0, , drop = FALSE]
Y0 <- Y[T == 0]

fit1 <- lm.fit(X1, Y1)
fit0 <- lm.fit(X0, Y0)

beta1 <- fit1$coefficients
beta0 <- fit0$coefficients
beta1[is.na(beta1)] <- 0
beta0[is.na(beta0)] <- 0

mu1 <- as.numeric(X %*% beta1)
mu0 <- as.numeric(X %*% beta0)

# AIPW / doubly robust ATE estimator
ate <- mean(mu1 - mu0 + T * (Y - mu1) / ps - (1 - T) * (Y - mu0) / (1 - ps))

# Influence function for standard error
phi <- (mu1 - mu0 + T * (Y - mu1) / ps - (1 - T) * (Y - mu0) / (1 - ps)) - ate
se <- sd(phi) / sqrt(nrow(D))

# 95% CI (normal approximation)
ci_low <- ate - 1.96 * se
ci_high <- ate + 1.96 * se

# Output coefficient row
out_row <- data.frame(
  run = 8,
  estimate = ate,
  conf_low = ci_low,
  conf_high = ci_high
)

out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print result
cat(sprintf("ATE (AIPW): %.6f\n", ate))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))
cat(sprintf("N used: %d\n", nrow(D)))
