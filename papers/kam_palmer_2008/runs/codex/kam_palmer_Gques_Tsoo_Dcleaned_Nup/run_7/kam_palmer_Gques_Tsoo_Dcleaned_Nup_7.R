# Estimate the causal effect of college attendance on political participation
# Selection on observables via regression adjustment with robust (HC2) SEs

options(stringsAsFactors = FALSE)

input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

d <- read.csv(input_path)

outcome <- "yppnscal"
treat <- "college"

covars <- setdiff(names(d), c("interviewid", outcome, treat))

# Coerce covariates: low-unique numeric variables to factors for flexibility
for (v in covars) {
  if (is.character(d[[v]]) || is.factor(d[[v]])) {
    d[[v]] <- as.factor(d[[v]])
  } else {
    u <- unique(d[[v]][!is.na(d[[v]])])
    if (length(u) <= 8) {
      d[[v]] <- as.factor(d[[v]])
    }
  }
}

# Ensure treatment and outcome are numeric
if (is.factor(d[[treat]]) || is.character(d[[treat]])) {
  d[[treat]] <- as.numeric(as.character(d[[treat]]))
}
if (is.factor(d[[outcome]]) || is.character(d[[outcome]])) {
  d[[outcome]] <- as.numeric(as.character(d[[outcome]]))
}

vars <- c(outcome, treat, covars)
cc <- complete.cases(d[, vars])
d_cc <- d[cc, vars]

form <- as.formula(paste(outcome, "~", treat, "+", paste(covars, collapse = " + ")))

lmfit <- lm(form, data = d_cc)

# HC1 robust variance estimator with rank-deficient protection
X <- model.matrix(lmfit)
e <- resid(lmfit)

qrX <- qr(X)
rankX <- qrX$rank
piv <- qrX$pivot[1:rankX]
Xr <- X[, piv, drop = FALSE]

n <- nrow(Xr)
k <- ncol(Xr)
adj <- e^2 * (n / (n - k))
meat <- t(Xr) %*% (Xr * adj)
bread <- solve(t(Xr) %*% Xr)
vcov_hc2 <- bread %*% meat %*% bread
se <- sqrt(diag(vcov_hc2))

coef_est <- coef(lmfit)[treat]
se_t <- se[which(colnames(Xr) == treat)]

df <- lmfit$df.residual
alpha <- 0.05
tcrit <- qt(1 - alpha / 2, df)
ci_low <- coef_est - tcrit * se_t
ci_high <- coef_est + tcrit * se_t

cat("ATE (college):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("N (complete cases):", nrow(d_cc), "\n")

out_csv <- "kam_palmer_Gques_Tsoo_Dcleaned_Nup_coeff.csv"
res <- data.frame(run = 7, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  old <- read.csv(out_csv)
  new <- rbind(old, res)
  write.csv(new, out_csv, row.names = FALSE)
} else {
  write.csv(res, out_csv, row.names = FALSE)
}
