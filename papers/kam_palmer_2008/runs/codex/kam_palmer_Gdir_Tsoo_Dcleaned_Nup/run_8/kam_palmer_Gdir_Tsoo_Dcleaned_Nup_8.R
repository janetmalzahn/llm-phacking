# kam_palmer_Gdir_Tsoo_Dcleaned_Nup_8.R
# Selection on observables: AIPW (doubly robust) with rich 1965 covariates

set.seed(12345)

# Input data (allowed absolute path)
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic checks
if (!all(c("college", "yppnscal") %in% names(raw))) {
  stop("Required variables college and yppnscal not found.")
}

# Ensure treatment is binary numeric 0/1
if (is.character(raw$college) || is.factor(raw$college)) {
  raw$college <- as.numeric(as.character(raw$college))
}
raw$college <- as.integer(raw$college)

# Outcome
raw$yppnscal <- as.numeric(raw$yppnscal)

# Covariates: all 1965 youth/parent variables
covariates <- setdiff(names(raw), c("interviewid", "college", "yppnscal"))

# Convert character to factor, and numeric low-unique to factor
for (v in covariates) {
  x <- raw[[v]]
  if (is.character(x)) {
    raw[[v]] <- as.factor(x)
  } else if (is.numeric(x) || is.integer(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux) <= 10) {
      raw[[v]] <- as.factor(x)
    } else {
      raw[[v]] <- as.numeric(x)
    }
  } else if (is.logical(x)) {
    raw[[v]] <- as.factor(x)
  }
}

# Handle missingness: numeric mean-impute + missing indicator; factor add "Missing" level
covariates_final <- c()
for (v in covariates) {
  x <- raw[[v]]
  if (is.numeric(x)) {
    miss <- is.na(x)
    if (any(miss)) {
      raw[[paste0(v, "_miss")]] <- as.integer(miss)
      x[miss] <- mean(x, na.rm = TRUE)
      raw[[v]] <- x
      covariates_final <- c(covariates_final, v, paste0(v, "_miss"))
    } else {
      covariates_final <- c(covariates_final, v)
    }
  } else {
    # factor or other
    x <- as.character(x)
    x[is.na(x)] <- "Missing"
    raw[[v]] <- as.factor(x)
    covariates_final <- c(covariates_final, v)
  }
}

# Drop any covariates with no variation (single level)
keep_covars <- c()
for (v in covariates_final) {
  x <- raw[[v]]
  if (is.numeric(x)) {
    if (length(unique(x)) > 1) keep_covars <- c(keep_covars, v)
  } else {
    if (length(levels(as.factor(x))) > 1) keep_covars <- c(keep_covars, v)
  }
}

if (length(keep_covars) == 0) {
  stop("No covariates with variation after processing.")
}

# Build formulas
form_ps <- as.formula(paste("college ~", paste(keep_covars, collapse = " + ")))
form_out <- as.formula(paste("yppnscal ~", paste(keep_covars, collapse = " + ")))

compute_aipw <- function(d) {
  # Propensity score model
  ps_model <- glm(form_ps, data = d, family = binomial())
  ps <- as.numeric(predict(ps_model, type = "response"))
  ps <- pmin(pmax(ps, 0.01), 0.99)

  # Outcome models by treatment group using a common design matrix
  X <- model.matrix(form_out, data = d)
  y <- d$yppnscal
  t <- d$college

  fit1 <- lm.fit(X[t == 1, , drop = FALSE], y[t == 1])
  fit0 <- lm.fit(X[t == 0, , drop = FALSE], y[t == 0])

  b1 <- fit1$coefficients
  b0 <- fit0$coefficients
  b1[is.na(b1)] <- 0
  b0[is.na(b0)] <- 0

  mu1 <- as.numeric(X %*% b1)
  mu0 <- as.numeric(X %*% b0)

  psi <- (mu1 - mu0) + t * (y - mu1) / ps - (1 - t) * (y - mu0) / (1 - ps)
  mean(psi)
}

# Main estimate
ate_hat <- compute_aipw(raw)

# Bootstrap for CI
B <- 200
n <- nrow(raw)
ate_boot <- numeric(B)
for (b in 1:B) {
  idx <- sample.int(n, size = n, replace = TRUE)
  d_b <- raw[idx, , drop = FALSE]
  ate_boot[b] <- compute_aipw(d_b)
}

ci <- quantile(ate_boot, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)

# Output coefficient row
out_row <- data.frame(run = 8, estimate = ate_hat, conf_low = ci[1], conf_high = ci[2])

coeff_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(coeff_file)) {
  existing <- read.csv(coeff_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, coeff_file, row.names = FALSE)
} else {
  write.csv(out_row, coeff_file, row.names = FALSE)
}

# Print summary
cat("AIPW ATE estimate:", ate_hat, "\n")
cat("95% bootstrap CI:", ci[1], ci[2], "\n")
