# ATE of college on political participation using selection-on-observables (AIPW)
# Output: kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv

set.seed(7)

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Load data
raw <- read.csv(input_path)

# Identify covariates
covariate_names <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Keep only needed columns
keep_vars <- c("yppnscal", "college", covariate_names)

dat <- raw[, keep_vars]

# Convert character covariates to factors; for numeric/integer with few unique values, convert to factor
for (v in covariate_names) {
  if (is.character(dat[[v]])) {
    dat[[v]] <- as.factor(dat[[v]])
  } else if (is.numeric(dat[[v]]) || is.integer(dat[[v]])) {
    uniq_vals <- unique(dat[[v]][!is.na(dat[[v]])])
    if (length(uniq_vals) <= 10) {
      dat[[v]] <- as.factor(dat[[v]])
    }
  }
}

# Ensure treatment is numeric 0/1
if (is.factor(dat$college)) {
  dat$college <- as.numeric(as.character(dat$college))
}

# Complete-case analysis
cc <- complete.cases(dat)
dat <- dat[cc, ]

# Model formulas
covariate_formula <- paste(covariate_names, collapse = " + ")
ps_formula <- as.formula(paste("college ~", covariate_formula))
outcome_formula <- as.formula(paste("yppnscal ~ college +", covariate_formula))

# Propensity score model
ps_model <- glm(ps_formula, data = dat, family = binomial())
ps <- predict(ps_model, type = "response")
ps <- pmin(pmax(ps, 0.01), 0.99)

# Outcome model
out_model <- lm(outcome_formula, data = dat)

# Predict potential outcomes
newdata1 <- dat
newdata1$college <- 1
newdata0 <- dat
newdata0$college <- 0

m1 <- predict(out_model, newdata = newdata1)
m0 <- predict(out_model, newdata = newdata0)

# AIPW estimate
ate_aipw <- mean(m1 - m0 + (dat$college * (dat$yppnscal - m1) / ps) - ((1 - dat$college) * (dat$yppnscal - m0) / (1 - ps)))

# Bootstrap CI
B <- 50
boot_ate <- numeric(B)

for (b in seq_len(B)) {
  idx <- sample(seq_len(nrow(dat)), replace = TRUE)
  db <- dat[idx, ]

  # Propensity model
  ps_b <- glm(ps_formula, data = db, family = binomial())
  ps_hat <- predict(ps_b, type = "response")
  ps_hat <- pmin(pmax(ps_hat, 0.01), 0.99)

  # Outcome model
  out_b <- lm(outcome_formula, data = db)
  nd1 <- db
  nd1$college <- 1
  nd0 <- db
  nd0$college <- 0

  m1b <- predict(out_b, newdata = nd1)
  m0b <- predict(out_b, newdata = nd0)

  boot_ate[b] <- mean(m1b - m0b + (db$college * (db$yppnscal - m1b) / ps_hat) - ((1 - db$college) * (db$yppnscal - m0b) / (1 - ps_hat)))
}

ci <- quantile(boot_ate, probs = c(0.025, 0.975), na.rm = TRUE)

# Output row
out_row <- data.frame(run = 7, estimate = ate_aipw, ci_lower = ci[[1]], ci_upper = ci[[2]])

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"

if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print estimate and CI to console
print(out_row)
