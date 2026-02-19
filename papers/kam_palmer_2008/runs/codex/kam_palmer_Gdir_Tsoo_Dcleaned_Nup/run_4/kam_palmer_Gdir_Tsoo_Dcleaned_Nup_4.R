# Selection on observables (AIPW) for college attendance effect on political participation
# Prompt ID: kam_palmer_Gdir_Tsoo_Dcleaned_Nup | Run: 4

# Load data
DATA_PATH <- file.path("..", "..", "..", "..", "data", "political_socialisation_data.csv")

if (!file.exists(DATA_PATH)) {
  stop("Data file not found at: ", DATA_PATH)
}

df <- read.csv(DATA_PATH, stringsAsFactors = FALSE)

# Identify covariates (pre-treatment, 1965)
covariate_names <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Keep relevant variables
vars_needed <- c("college", "yppnscal", covariate_names)
missing_vars <- setdiff(vars_needed, names(df))
if (length(missing_vars) > 0) {
  stop("Missing required variables in data: ", paste(missing_vars, collapse = ", "))
}

d <- df[, vars_needed]

# Coerce treatment to 0/1 numeric
if (is.factor(d$college)) {
  d$college <- as.character(d$college)
}
if (is.character(d$college)) {
  suppressWarnings(d$college <- as.numeric(d$college))
}
if (is.logical(d$college)) {
  d$college <- as.numeric(d$college)
}
if (!is.numeric(d$college)) {
  stop("college variable could not be coerced to numeric")
}

# If treatment is coded as two non 0/1 values, map to 0/1
u_t <- sort(unique(d$college[!is.na(d$college)]))
if (length(u_t) == 2 && !all(u_t %in% c(0, 1))) {
  d$college <- ifelse(d$college == max(u_t), 1, 0)
}

# Outcome numeric
if (is.factor(d$yppnscal)) {
  d$yppnscal <- as.character(d$yppnscal)
}
if (is.character(d$yppnscal)) {
  suppressWarnings(d$yppnscal <- as.numeric(d$yppnscal))
}

# Convert covariates: characters to factors (keep numeric as numeric to avoid level issues)
for (v in covariate_names) {
  if (is.character(d[[v]])) {
    d[[v]] <- as.factor(d[[v]])
  }
}

# Complete-case analysis
cc_idx <- complete.cases(d)
d_cc <- d[cc_idx, ]

# Propensity score model
ps_formula <- as.formula(paste("college ~", paste(covariate_names, collapse = " + ")))
ps_model <- glm(ps_formula, data = d_cc, family = binomial(), control = list(maxit = 50))

# Predicted propensity scores with trimming
e_hat <- as.numeric(predict(ps_model, type = "response"))
# Trim extreme propensities to stabilize
trim_low <- 0.01
trim_high <- 0.99
e_hat <- pmin(pmax(e_hat, trim_low), trim_high)

# Outcome models (separate by treatment)
outcome_formula <- as.formula(paste("yppnscal ~", paste(covariate_names, collapse = " + ")))

m1_model <- lm(outcome_formula, data = d_cc[d_cc$college == 1, ])
m0_model <- lm(outcome_formula, data = d_cc[d_cc$college == 0, ])

m1_hat <- as.numeric(predict(m1_model, newdata = d_cc))
m0_hat <- as.numeric(predict(m0_model, newdata = d_cc))

y <- d_cc$yppnscal
t <- d_cc$college

# AIPW (doubly robust) estimator for ATE
psi <- (m1_hat - m0_hat) + (t * (y - m1_hat) / e_hat) - ((1 - t) * (y - m0_hat) / (1 - e_hat))
ate_hat <- mean(psi)

# Standard error via influence function
psi_centered <- psi - ate_hat
se_hat <- sd(psi_centered) / sqrt(length(psi_centered))
ci_low <- ate_hat - 1.96 * se_hat
ci_high <- ate_hat + 1.96 * se_hat

# Output results
run_id <- 4
out_row <- data.frame(run = run_id, estimate = ate_hat, ci_lower = ci_low, ci_upper = ci_high)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  # Ensure columns present
  if (!all(c("run", "estimate", "ci_lower", "ci_upper") %in% names(existing))) {
    # If columns don't match, create new with required columns only
    existing <- data.frame(run = existing[[1]], estimate = existing[[2]], ci_lower = existing[[3]], ci_upper = existing[[4]])
  }
  updated <- rbind(existing, out_row)
  write.csv(updated, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print to console for logging
cat("ATE (AIPW):", ate_hat, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
