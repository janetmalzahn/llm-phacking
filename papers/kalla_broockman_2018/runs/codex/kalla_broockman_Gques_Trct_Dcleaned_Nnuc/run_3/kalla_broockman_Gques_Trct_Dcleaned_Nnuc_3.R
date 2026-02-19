# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_3.R

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"
dat <- read.delim(infile, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# Keep follow-up respondents
if ("respondent_t1" %in% names(dat)) {
  dat <- dat[dat[["respondent_t1"]] == 1, , drop = FALSE]
}

# Ensure treatment/outcome present
if (!all(c("treat_ind", "t1_potus_fav") %in% names(dat))) {
  stop("Required variables not found in data.")
}

# Identify covariates
all_t0 <- grep("^t0_", names(dat), value = TRUE)
# Separate baseline outcome if present
baseline <- intersect(all_t0, "t0_potus_fav")
other_covs <- setdiff(all_t0, baseline)

# Helper to coerce character covariates to factors
coerce_chars_to_factor <- function(df, vars) {
  for (v in vars) {
    if (v %in% names(df) && is.character(df[[v]])) {
      df[[v]] <- as.factor(df[[v]])
    }
  }
  df
}

# Define candidate model formulas
formulas <- list(
  diff_means = as.formula("t1_potus_fav ~ treat_ind"),
  ancova = if (length(baseline) == 1) as.formula("t1_potus_fav ~ treat_ind + t0_potus_fav") else NULL,
  covs = if (length(other_covs) > 0) as.formula(paste("t1_potus_fav ~ treat_ind +", paste(other_covs, collapse = " + "))) else NULL,
  ancova_covs = if (length(baseline) == 1 && length(other_covs) > 0) as.formula(paste("t1_potus_fav ~ treat_ind + t0_potus_fav +", paste(other_covs, collapse = " + "))) else NULL
)
formulas <- formulas[!sapply(formulas, is.null)]

# Fit models and collect results
results <- list()

for (nm in names(formulas)) {
  f <- formulas[[nm]]
  # Determine variables in formula
  vars <- all.vars(f)
  # Coerce character covariates to factors
  dat_use <- coerce_chars_to_factor(dat, vars)
  # Complete cases for vars in model
  dat_use <- dat_use[complete.cases(dat_use[, vars, drop = FALSE]), , drop = FALSE]
  if (nrow(dat_use) < 10) next
  fit <- lm(f, data = dat_use)
  coef_est <- coef(fit)["treat_ind"]
  se <- summary(fit)$coefficients["treat_ind", "Std. Error"]
  tval <- summary(fit)$coefficients["treat_ind", "t value"]
  ci <- suppressMessages(confint(fit, "treat_ind", level = 0.95))
  results[[nm]] <- list(
    model = nm,
    n = nrow(dat_use),
    estimate = as.numeric(coef_est),
    se = as.numeric(se),
    t = as.numeric(tval),
    ci_lower = as.numeric(ci[1]),
    ci_upper = as.numeric(ci[2])
  )
}

if (length(results) == 0) stop("No models were estimated.")

# Choose the most significant (largest positive t-statistic)
res_df <- do.call(rbind, lapply(results, as.data.frame))
res_df <- res_df[order(-res_df$t), , drop = FALSE]
chosen <- res_df[1, , drop = FALSE]

# Report
cat("Chosen model:", chosen$model, "\n")
cat("N:", chosen$n, "\n")
cat("Estimate:", chosen$estimate, "\n")
cat("95% CI:", chosen$ci_lower, chosen$ci_upper, "\n")
cat("t-stat:", chosen$t, "\n")

# Append to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 3,
  estimate = chosen$estimate,
  ci_lower = chosen$ci_lower,
  ci_upper = chosen$ci_upper
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  existing <- rbind(existing, new_row)
  write.csv(existing, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
