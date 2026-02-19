# Kam & Palmer (2008) - Selection on Observables ATE

# Read data (input path allowed outside cwd)
input_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

df <- read.csv(input_path, stringsAsFactors = FALSE)

# Ensure treatment and outcome exist
if (!("college" %in% names(df))) stop("Missing treatment variable: college")
if (!("yppnscal" %in% names(df))) stop("Missing outcome variable: yppnscal")

# Keep outcome and treatment as numeric
# Coerce logical/character to numeric if needed
if (is.character(df$college) || is.logical(df$college)) df$college <- as.numeric(df$college)
if (is.character(df$yppnscal) || is.logical(df$yppnscal)) df$yppnscal <- as.numeric(df$yppnscal)

# Identify covariates: all 1965 youth/parent variables
covariate_names <- names(df)[grepl("^(y1965_|p1965_)", names(df))]

# Drop any covariates that are entirely missing
covariate_names <- covariate_names[!sapply(df[covariate_names], function(x) all(is.na(x)))]

# Basic type handling for covariates
for (v in covariate_names) {
  if (is.character(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.logical(df[[v]])) {
    df[[v]] <- as.factor(df[[v]])
  } else if (is.numeric(df[[v]])) {
    # If numeric but looks categorical (few integer levels), treat as factor
    x <- df[[v]]
    ux <- unique(x[!is.na(x)])
    if (length(ux) > 0 && length(ux) <= 6 && all(abs(ux - round(ux)) < 1e-8)) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
}

# Build formula
rhs <- c("college", covariate_names)
form <- as.formula(paste("yppnscal ~", paste(rhs, collapse = " + ")))

# Fit OLS with listwise deletion for missingness
fit <- lm(form, data = df, na.action = na.omit)

# Robust (HC1) variance for coefficient on college
X <- model.matrix(fit)
u <- residuals(fit)
n <- nrow(X)

# Handle possible rank deficiency (aliased coefficients)
qrX <- qr(X)
rank <- qrX$rank
pivot <- qrX$pivot
keep <- pivot[1:rank]

Xr <- X[, keep, drop = FALSE]
XtX_inv <- solve(crossprod(Xr))
Xu <- Xr * u
meat <- crossprod(Xu)
vcov_hc0 <- XtX_inv %*% meat %*% XtX_inv
vcov_hc1 <- (n / (n - rank)) * vcov_hc0

se_hc1 <- rep(NA_real_, ncol(X))
se_hc1[keep] <- sqrt(diag(vcov_hc1))
names(se_hc1) <- colnames(X)

coef_hat <- coef(fit)

# Handle college coefficient name robustly
coef_name <- if ("college" %in% names(coef_hat)) {
  "college"
} else {
  # If college was coerced to factor by lm for some reason
  grep("^college", names(coef_hat), value = TRUE)[1]
}

est <- unname(coef_hat[coef_name])
se <- unname(se_hc1[coef_name])

# 95% CI
alpha <- 0.05
t_crit <- qt(1 - alpha/2, df = n - rank)
ci_low <- est - t_crit * se
ci_high <- est + t_crit * se

# Report to console
cat(sprintf("ATE (college): %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to CSV in current working directory
out_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 3, estimate = est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_file)) {
  # Append without duplicating headers
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
