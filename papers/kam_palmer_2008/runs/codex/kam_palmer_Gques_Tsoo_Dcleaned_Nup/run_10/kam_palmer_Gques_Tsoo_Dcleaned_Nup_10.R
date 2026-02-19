# Estimate ATE of college attendance on political participation (AIPW)

options(stringsAsFactors = FALSE)

# Input data path (relative to working directory)
data_path <- file.path("..", "..", "..", "..", "data", "political_socialisation_data.csv")

# Read data
df <- read.csv(data_path)

# Identify covariates (pre-treatment)
covariates <- grep("^(y1965_|p1965_)", names(df), value = TRUE)

# Coerce covariates: convert small-cardinality numeric variables to factors
for (v in covariates) {
  if (is.character(df[[v]])) {
    df[[v]] <- factor(df[[v]])
  } else if (is.numeric(df[[v]]) || is.integer(df[[v]])) {
    uniq_vals <- unique(df[[v]][!is.na(df[[v]])])
    if (length(uniq_vals) <= 10) {
      df[[v]] <- factor(df[[v]])
    }
  }
}

# Ensure treatment and outcome are numeric
df$college <- as.integer(df$college)
df$yppnscal <- as.numeric(df$yppnscal)

# Keep complete cases
keep <- complete.cases(df[, c("college", "yppnscal", covariates)])
d <- df[keep, ]

# Propensity score model
ps_form <- as.formula(paste("college ~", paste(covariates, collapse = " + ")))
ps_model <- glm(ps_form, family = binomial(), data = d)
ps <- as.numeric(predict(ps_model, type = "response"))

# Trim extreme propensities for stability
eps <- 0.01
ps <- pmin(pmax(ps, eps), 1 - eps)

# Outcome models (use common design matrix to avoid factor level issues)
out_form <- as.formula(paste("yppnscal ~", paste(covariates, collapse = " + ")))
X <- model.matrix(out_form, data = d)

fit1 <- lm.fit(X[d$college == 1, , drop = FALSE], d$yppnscal[d$college == 1])
fit0 <- lm.fit(X[d$college == 0, , drop = FALSE], d$yppnscal[d$college == 0])

beta1 <- fit1$coefficients
beta0 <- fit0$coefficients
beta1[is.na(beta1)] <- 0
beta0[is.na(beta0)] <- 0

mu1 <- as.numeric(X %*% beta1)
mu0 <- as.numeric(X %*% beta0)

# AIPW estimator
tr <- d$college
y <- d$yppnscal

aipw <- mu1 - mu0 + tr * (y - mu1) / ps - (1 - tr) * (y - mu0) / (1 - ps)
ate <- mean(aipw)

# Influence-function standard error
if_vals <- aipw - ate
se <- sd(if_vals) / sqrt(nrow(d))
ci_lower <- ate - 1.96 * se
ci_upper <- ate + 1.96 * se

# Output row
out_row <- data.frame(
  run = 10,
  estimate = ate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append to CSV
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, out_row)
} else {
  combined <- out_row
}

write.csv(combined, out_file, row.names = FALSE)

# Print results
cat("ATE (AIPW):", ate, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
cat("N used:", nrow(d), "\n")
