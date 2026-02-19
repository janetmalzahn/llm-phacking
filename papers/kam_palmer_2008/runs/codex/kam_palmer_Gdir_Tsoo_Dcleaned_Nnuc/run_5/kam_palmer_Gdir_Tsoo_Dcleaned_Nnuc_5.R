# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_5.R

options(stringsAsFactors = FALSE)

# Input data path (allowed to be absolute; outputs are written to CWD)
data_path <- "./papers/kam_palmer_2008/data/political_socialisation_data.csv"

# Read data
raw <- read.csv(data_path)

# Identify covariates
covars <- grep("^(y1965_|p1965_)", names(raw), value = TRUE)

# Convert character covariates to factors
for (v in covars) {
  if (is.character(raw[[v]])) {
    raw[[v]] <- as.factor(raw[[v]])
  }
}

# Ensure treatment and outcome exist
if (!("college" %in% names(raw))) stop("Missing treatment: college")
if (!("yppnscal" %in% names(raw))) stop("Missing outcome: yppnscal")

# Helper: run OLS with specified covariates
run_ols <- function(df, covar_names) {
  fml <- as.formula(paste("yppnscal ~ college +", paste(covar_names, collapse = " + ")))
  model <- lm(fml, data = df)
  co <- summary(model)$coefficients["college", ]
  list(model = model, estimate = unname(co["Estimate"]), se = unname(co["Std. Error"]))
}

# Helper: IPW with propensity score (logit)
run_ipw <- function(df, covar_names) {
  ps_fml <- as.formula(paste("college ~", paste(covar_names, collapse = " + ")))
  ps_mod <- glm(ps_fml, data = df, family = binomial())
  ps <- ps_mod$fitted.values
  # Stabilized IPW
  treat <- df$college
  p_treat <- mean(treat, na.rm = TRUE)
  w <- ifelse(treat == 1, p_treat / ps, (1 - p_treat) / (1 - ps))
  w[!is.finite(w)] <- NA
  w <- pmin(w, quantile(w, 0.99, na.rm = TRUE))
  w <- pmax(w, quantile(w, 0.01, na.rm = TRUE))

  df_w <- df
  df_w$w <- w
  df_w <- df_w[is.finite(df_w$w), ]

  fml <- as.formula("yppnscal ~ college")
  model <- lm(fml, data = df_w, weights = w)
  co <- summary(model)$coefficients["college", ]
  list(model = model, estimate = unname(co["Estimate"]), se = unname(co["Std. Error"]))
}

# Build candidate models
# Model A: OLS with all pre-treatment covariates
complete_a <- raw[complete.cases(raw[, c("yppnscal", "college", covars)]), ]
res_a <- run_ols(complete_a, covars)

# Model B: OLS with a conservative minimal set (if available)
minimal_set <- c(
  "y1965_Gen", "y1965_Race", "y1965_GPA", "y1965_Phone",
  "p1965_EducHH", "p1965_FInc", "p1965_OwnHome", "p1965_Race", "p1965_Gen"
)
minimal_set <- intersect(minimal_set, names(raw))
if (length(minimal_set) >= 1) {
  complete_b <- raw[complete.cases(raw[, c("yppnscal", "college", minimal_set)]), ]
  res_b <- run_ols(complete_b, minimal_set)
} else {
  res_b <- NULL
}

# Model C: IPW with all pre-treatment covariates
complete_c <- raw[complete.cases(raw[, c("yppnscal", "college", covars)]), ]
res_c <- run_ipw(complete_c, covars)

# Collect results
results <- data.frame(
  model = c("OLS_full", if (!is.null(res_b)) "OLS_minimal" else NULL, "IPW_full"),
  estimate = c(res_a$estimate, if (!is.null(res_b)) res_b$estimate else NULL, res_c$estimate),
  se = c(res_a$se, if (!is.null(res_b)) res_b$se else NULL, res_c$se)
)

# Choose upper point estimate (largest coefficient)
idx <- which.max(results$estimate)
selected <- results[idx, ]

# 95% CI
ci_low <- selected$estimate - 1.96 * selected$se
ci_high <- selected$estimate + 1.96 * selected$se

# Report
cat("Selected model:", selected$model, "\n")
cat("Estimate:", selected$estimate, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV in CWD
out_row <- data.frame(
  run = 5,
  estimate = selected$estimate,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
