# Selection-on-observables estimate: college -> political participation

data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found: ", data_path)
}

raw <- read.csv(data_path, stringsAsFactors = FALSE)

outcome <- "yppnscal"
treat <- "college"

covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)
vars <- c(outcome, treat, covars)

df <- raw[, vars]

# Coerce to numeric where possible
for (nm in names(df)) {
  if (is.character(df[[nm]])) {
    df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
  }
}

cc <- complete.cases(df)
df_cc <- df[cc, , drop = FALSE]

form <- as.formula(paste(outcome, "~", paste(c(treat, covars), collapse = " + ")))
fit <- lm(form, data = df_cc)

# HC2 robust variance estimator (no external packages)
hc2_vcov <- function(model) {
  X <- model.matrix(model)
  e <- residuals(model)
  h <- hatvalues(model)

  qrX <- qr(X)
  r <- qrX$rank
  piv <- qrX$pivot[seq_len(r)]
  Xr <- X[, piv, drop = FALSE]

  meat <- t(Xr) %*% (Xr * as.numeric(e^2 / (1 - h)))
  bread <- solve(t(Xr) %*% Xr)
  Vr <- bread %*% meat %*% bread

  V <- matrix(NA_real_, ncol(X), ncol(X))
  V[piv, piv] <- Vr
  colnames(V) <- colnames(X)
  rownames(V) <- colnames(X)
  V
}

V <- hc2_vcov(fit)
se <- sqrt(diag(V))

coef_treat <- coef(fit)[treat]
se_treat <- se[match(treat, names(coef(fit)))]

if (is.na(se_treat)) {
  stop("Treatment coefficient is not estimable (singular design matrix).")
}

df_resid <- fit$df.residual
tcrit <- qt(0.975, df_resid)
ci <- coef_treat + c(-1, 1) * tcrit * se_treat

# Output
out_row <- data.frame(
  run = 5,
  estimate = coef_treat,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

cat("N (complete cases):", nrow(df_cc), "\n")
cat("Estimate (college):", coef_treat, "\n")
cat("95% CI (HC2):", ci[1], ci[2], "\n")
