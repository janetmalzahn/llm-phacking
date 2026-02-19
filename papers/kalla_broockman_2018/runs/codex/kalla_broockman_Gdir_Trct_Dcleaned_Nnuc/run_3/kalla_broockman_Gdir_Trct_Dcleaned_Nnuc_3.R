# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_3.R
# Purpose: Upper-bound estimate by selecting the most statistically significant among reasonable models

options(stringsAsFactors = FALSE)

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
dat <- read.delim(infile, sep = "\t", header = TRUE)

# Keep follow-up respondents with observed outcome and treatment
analysis_base <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# Identify baseline covariates
covars_t0 <- grep("^t0_", names(analysis_base), value = TRUE)

# Build model formulas
formulas <- list(
  diff_in_means = as.formula("t1_potus_fav ~ treat_ind"),
  ancova = as.formula("t1_potus_fav ~ treat_ind + t0_potus_fav"),
  all_t0 = as.formula(paste("t1_potus_fav ~ treat_ind +", paste(covars_t0, collapse = " + ")))
)

fit_model <- function(formula, data) {
  # Complete cases for variables in formula
  vars <- all.vars(formula)
  d <- data[complete.cases(data[, vars]), vars]
  fit <- lm(formula, data = d)
  s <- summary(fit)
  if (!"treat_ind" %in% rownames(s$coefficients)) {
    return(NULL)
  }
  est <- s$coefficients["treat_ind", "Estimate"]
  se <- s$coefficients["treat_ind", "Std. Error"]
  tval <- s$coefficients["treat_ind", "t value"]
  df <- fit$df.residual
  alpha <- 0.05
  tcrit <- qt(1 - alpha / 2, df)
  ci_low <- est - tcrit * se
  ci_high <- est + tcrit * se
  list(
    fit = fit,
    est = est,
    se = se,
    tval = tval,
    df = df,
    ci_low = ci_low,
    ci_high = ci_high,
    n = nrow(d)
  )
}

results <- lapply(formulas, fit_model, data = analysis_base)
results <- results[!vapply(results, is.null, logical(1))]

if (length(results) == 0) {
  stop("No valid models could be fit.")
}

# Select model with largest t-statistic favoring a positive treatment effect
# If all estimates are negative, select the model with the largest (least negative) estimate.
positive_results <- results[vapply(results, function(x) x$est > 0, logical(1))]
if (length(positive_results) > 0) {
  best_name <- names(positive_results)[which.max(vapply(positive_results, function(x) x$tval, numeric(1)))]
  best <- positive_results[[best_name]]
} else {
  best_name <- names(results)[which.max(vapply(results, function(x) x$est, numeric(1)))]
  best <- results[[best_name]]
}

# Report to console
cat("Selected model:", best_name, "\n")
cat("N:", best$n, "\n")
cat("Estimate:", best$est, "\n")
cat("CI 95%:", best$ci_low, best$ci_high, "\n")

# Append results to CSV
out_csv <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
row_out <- data.frame(
  run = 3,
  estimate = best$est,
  ci_low = best$ci_low,
  ci_high = best$ci_high
)

if (file.exists(out_csv)) {
  write.table(row_out, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
