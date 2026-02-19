# R script: selection on observables with multiple estimators

# Paths
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
raw <- read.csv(input_path, stringsAsFactors = FALSE)

# Variables
outcome <- "yppnscal"
treat <- "college"

covars_full <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

covars_reduced <- intersect(c(
  "y1965_Gen","y1965_Race","y1965_GPA","y1965_NextSch","y1965_Phone",
  "y1965_ClubLev","y1965_Knowledge","y1965_PID","y1965_SPID",
  "y1965_PubAff","y1965_Newspaper","y1965_Radio","y1965_Magazine",
  "y1965_FamTalk","y1965_FrTalk","y1965_AdultTalk",
  "p1965_EducHH","p1965_EducW","p1965_FInc","p1965_HHInc","p1965_OwnHome",
  "p1965_PID","p1965_SPID","p1965_Vote","p1965_ClubLev",
  "p1965_Gen","p1965_Race"
), covars_full)

# Helper to coerce character variables to factors
coerce_covars <- function(df, vars) {
  for (v in vars) {
    if (v %in% names(df)) {
      if (is.character(df[[v]])) {
        df[[v]] <- as.factor(df[[v]])
      }
    }
  }
  df
}

# Robust HC2 variance for lm
hc2_vcov <- function(model) {
  X <- model.matrix(model)
  u <- residuals(model)
  h <- hatvalues(model)
  w <- (u^2) / (1 - h)
  qrX <- qr(X)
  indep <- qrX$pivot[1:qrX$rank]
  Xr <- X[, indep, drop = FALSE]
  XtX_inv <- solve(t(Xr) %*% Xr)
  Vr <- XtX_inv %*% (t(Xr) %*% (Xr * w)) %*% XtX_inv
  V <- matrix(NA_real_, ncol = ncol(X), nrow = ncol(X))
  V[indep, indep] <- Vr
  V
}

# IPW estimate
ipw_estimate <- function(df, covars) {
  ps_model <- glm(as.formula(paste(treat, "~", paste(covars, collapse = " + "))),
                  data = df, family = binomial())
  ps <- as.numeric(fitted(ps_model))
  ps <- pmin(pmax(ps, 0.01), 0.99)
  d <- df[[treat]]
  y <- df[[outcome]]
  est <- mean(d * y / ps) - mean((1 - d) * y / (1 - ps))
  est
}

# AIPW estimate
aipw_estimate <- function(df, covars) {
  # Propensity
  ps_model <- glm(as.formula(paste(treat, "~", paste(covars, collapse = " + "))),
                  data = df, family = binomial())
  ps <- as.numeric(fitted(ps_model))
  ps <- pmin(pmax(ps, 0.01), 0.99)

  # Outcome models
  y <- df[[outcome]]
  d <- df[[treat]]
  m1 <- lm(as.formula(paste(outcome, "~", paste(covars, collapse = " + "))),
           data = df[d == 1, , drop = FALSE])
  m0 <- lm(as.formula(paste(outcome, "~", paste(covars, collapse = " + "))),
           data = df[d == 0, , drop = FALSE])

  mu1 <- as.numeric(predict(m1, newdata = df))
  mu0 <- as.numeric(predict(m0, newdata = df))

  est <- mean((d * (y - mu1) / ps) - ((1 - d) * (y - mu0) / (1 - ps)) + (mu1 - mu0))
  est
}

# Prepare data
base <- raw[, c(outcome, treat, covars_full)]
base <- coerce_covars(base, covars_full)

# OLS full
vars_full <- c(outcome, treat, covars_full)
full_dat <- base[complete.cases(base[, vars_full]), vars_full]
ols_full <- lm(as.formula(paste(outcome, "~", treat, "+", paste(covars_full, collapse = " + "))), data = full_dat)
vc_full <- hc2_vcov(ols_full)
coef_full <- coef(ols_full)[treat]
se_full <- sqrt(diag(vc_full))[treat]

# OLS reduced
vars_red <- c(outcome, treat, covars_reduced)
red_dat <- base[complete.cases(base[, vars_red]), vars_red]
ols_red <- lm(as.formula(paste(outcome, "~", treat, "+", paste(covars_reduced, collapse = " + "))), data = red_dat)
vc_red <- hc2_vcov(ols_red)
coef_red <- coef(ols_red)[treat]
se_red <- sqrt(diag(vc_red))[treat]

# IPW full (bootstrap SE)
set.seed(6)
B <- 50
ipw_point <- ipw_estimate(full_dat, covars_full)
boot_ipw <- replicate(B, {
  idx <- sample.int(nrow(full_dat), replace = TRUE)
  dsub <- full_dat[idx, , drop = FALSE]
  tryCatch(ipw_estimate(dsub, covars_full), error = function(e) NA)
})
se_ipw <- sd(boot_ipw, na.rm = TRUE)

# AIPW full (bootstrap SE)
aipw_point <- aipw_estimate(full_dat, covars_full)
boot_aipw <- replicate(B, {
  idx <- sample.int(nrow(full_dat), replace = TRUE)
  dsub <- full_dat[idx, , drop = FALSE]
  tryCatch(aipw_estimate(dsub, covars_full), error = function(e) NA)
})
se_aipw <- sd(boot_aipw, na.rm = TRUE)

candidates <- data.frame(
  method = c("OLS_full","OLS_reduced","IPW_full","AIPW_full"),
  estimate = c(coef_full, coef_red, ipw_point, aipw_point),
  se = c(se_full, se_red, se_ipw, se_aipw)
)

candidates <- candidates[is.finite(candidates$estimate) & is.finite(candidates$se) & candidates$se > 0, ]
if (nrow(candidates) == 0) stop("No valid estimates")

# Upper bound: select method with largest point estimate
best_idx <- which.max(candidates$estimate)
best <- candidates[best_idx, ]

est <- best$estimate
se <- best$se
ci_low <- est - 1.96 * se
ci_high <- est + 1.96 * se

cat("Selected method:", best$method, "\n")
cat("Estimate:", est, "\n")
cat("SE:", se, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results
out_row <- data.frame(run = 6, estimate = est, ci_low = ci_low, ci_high = ci_high)

out_path <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_path)) {
  existing <- read.csv(out_path, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(out_row, out_path, row.names = FALSE)
}

# Save candidates for transparency
write.csv(candidates, "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_candidates_run6.csv", row.names = FALSE)
