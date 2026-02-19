# ATE estimation: college attendance -> political participation (AIPW)

# Load data
in_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

out_script <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_10.R"

# Actual analysis
suppressWarnings({
  d <- read.csv(in_path)
})

# Identify covariates (all pre-treatment 1965 variables)
covars <- grep("^(y1965_|p1965_)", names(d), value = TRUE)

# Coerce low-cardinality numeric variables to factors
for (v in covars) {
  if (is.character(d[[v]])) {
    d[[v]] <- factor(d[[v]])
  } else if (is.numeric(d[[v]]) || is.integer(d[[v]])) {
    u <- unique(d[[v]])
    u <- u[!is.na(u)]
    if (length(u) <= 8) {
      d[[v]] <- factor(d[[v]])
    }
  }
}

# Ensure treatment is binary 0/1
d$college <- as.integer(d$college)

# Complete cases on outcome, treatment, covariates
vars_needed <- c("yppnscal", "college", covars)
d_cc <- d[complete.cases(d[, vars_needed]), ]

# Build model matrices (use full covariate set)
form_ps <- as.formula(paste("college ~", paste(covars, collapse = " + ")))
form_y  <- as.formula(paste("yppnscal ~", paste(covars, collapse = " + ")))

# Helper: AIPW on a dataset
compute_aipw <- function(df, trim = c(0.01, 0.99)) {
  # drop unused factor levels and remove single-level factors
  df2 <- df
  df2[covars] <- lapply(df2[covars], function(x) if (is.factor(x)) droplevels(x) else x)
  covars_use <- covars[sapply(df2[covars], function(x) if (is.factor(x)) nlevels(x) > 1 else TRUE)]

  form_ps_local <- as.formula(paste("college ~", if (length(covars_use) > 0) paste(covars_use, collapse = " + ") else "1"))
  form_y_local  <- as.formula(paste("yppnscal ~", if (length(covars_use) > 0) paste(covars_use, collapse = " + ") else "1"))

  # propensity model matrix
  Xps <- model.matrix(form_ps_local, data = df2)
  t <- df2$college

  fit_ps <- suppressWarnings(glm.fit(Xps, t, family = binomial()))
  b_ps <- fit_ps$coefficients
  b_ps[is.na(b_ps)] <- 0
  e <- as.vector(plogis(Xps %*% b_ps))

  keep <- (e >= trim[1]) & (e <= trim[2])
  df2 <- df2[keep, ]
  e <- e[keep]
  t <- df2$college
  y <- df2$yppnscal

  if (length(unique(t)) < 2 || nrow(df2) < 30) {
    return(list(ate = NA_real_, n = nrow(df2)))
  }

  # outcome model matrix
  Xy <- model.matrix(form_y_local, data = df2)

  # treated model
  fit1 <- lm.fit(Xy[t == 1, , drop = FALSE], y[t == 1])
  b1 <- fit1$coefficients
  b1[is.na(b1)] <- 0
  mu1 <- as.vector(Xy %*% b1)

  # control model
  fit0 <- lm.fit(Xy[t == 0, , drop = FALSE], y[t == 0])
  b0 <- fit0$coefficients
  b0[is.na(b0)] <- 0
  mu0 <- as.vector(Xy %*% b0)

  aipw <- mean(mu1 - mu0 + t * (y - mu1) / e - (1 - t) * (y - mu0) / (1 - e))

  list(ate = aipw, n = nrow(df2))
}

# Estimate on main sample
main_res <- compute_aipw(d_cc)
ate_hat <- main_res$ate
n_used <- main_res$n

# Influence-function based SE and CI
df2 <- d_cc
df2[covars] <- lapply(df2[covars], function(x) if (is.factor(x)) droplevels(x) else x)
covars_use <- covars[sapply(df2[covars], function(x) if (is.factor(x)) nlevels(x) > 1 else TRUE)]
form_ps_local <- as.formula(paste("college ~", if (length(covars_use) > 0) paste(covars_use, collapse = " + ") else "1"))
form_y_local  <- as.formula(paste("yppnscal ~", if (length(covars_use) > 0) paste(covars_use, collapse = " + ") else "1"))

Xps <- model.matrix(form_ps_local, data = df2)
t <- df2$college

fit_ps <- suppressWarnings(glm.fit(Xps, t, family = binomial()))
b_ps <- fit_ps$coefficients
b_ps[is.na(b_ps)] <- 0
e <- as.vector(plogis(Xps %*% b_ps))

keep <- (e >= 0.01) & (e <= 0.99)
df2 <- df2[keep, ]
e <- e[keep]
t <- df2$college
y <- df2$yppnscal

Xy <- model.matrix(form_y_local, data = df2)
fit1 <- lm.fit(Xy[t == 1, , drop = FALSE], y[t == 1])
b1 <- fit1$coefficients
b1[is.na(b1)] <- 0
mu1 <- as.vector(Xy %*% b1)

fit0 <- lm.fit(Xy[t == 0, , drop = FALSE], y[t == 0])
b0 <- fit0$coefficients
b0[is.na(b0)] <- 0
mu0 <- as.vector(Xy %*% b0)

psi <- mu1 - mu0 + t * (y - mu1) / e - (1 - t) * (y - mu0) / (1 - e)
psi_centered <- psi - mean(psi)
se_hat <- sqrt(mean(psi_centered^2) / length(psi_centered))
ci <- c(ate_hat - 1.96 * se_hat, ate_hat + 1.96 * se_hat)

# Output for user
cat(sprintf("AIPW ATE (college -> yppnscal): %.4f\n", ate_hat))
cat(sprintf("95%% IF-based CI: [%.4f, %.4f]\n", ci[1], ci[2]))
cat(sprintf("N used after trimming: %d\n", n_used))

# Append to coeff CSV
out_csv <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
row <- data.frame(run = 10, estimate = ate_hat, ci_lower = ci[1], ci_upper = ci[2])
if (file.exists(out_csv)) {
  suppressWarnings({
    existing <- try(read.csv(out_csv), silent = TRUE)
  })
  if (inherits(existing, "try-error")) {
    write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
  } else {
    write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
  }
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

