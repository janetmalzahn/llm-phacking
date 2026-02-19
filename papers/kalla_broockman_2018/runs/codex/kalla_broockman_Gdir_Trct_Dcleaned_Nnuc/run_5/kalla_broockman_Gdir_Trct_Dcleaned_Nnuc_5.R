# R analysis for kalla_broockman_Gdir_Trct_Dcleaned_Nnuc run 5

# Load data
input_path <- "../../../data/NC_Canvass_2016.tab"

df <- read.delim(input_path, stringsAsFactors = FALSE)

# Restrict to respondents with post-treatment outcome
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), , drop = FALSE]

# Identify baseline covariates
all_t0_vars <- grep("^t0_", names(analysis_df), value = TRUE)

# Ensure t0_potus_fav is included in covariates if present
has_t0_potus_fav <- "t0_potus_fav" %in% all_t0_vars

# Build candidate models
models <- list(
  list(name = "diff_means", formula = as.formula("t1_potus_fav ~ treat_ind")),
  list(name = "ancova_baseline", formula = as.formula("t1_potus_fav ~ treat_ind + t0_potus_fav"))
)

if (length(all_t0_vars) > 0) {
  full_formula <- paste("t1_potus_fav ~ treat_ind +", paste(all_t0_vars, collapse = " + "))
  models[[length(models) + 1]] <- list(name = "ancova_all_t0", formula = as.formula(full_formula))
}

# Fit models and collect results
results <- data.frame(
  model = character(),
  n = integer(),
  estimate = numeric(),
  se = numeric(),
  p_value = numeric(),
  ci_lower = numeric(),
  ci_upper = numeric(),
  stringsAsFactors = FALSE
)

for (m in models) {
  # Use model.frame to drop rows with missing data for this formula
  mf <- model.frame(m$formula, data = analysis_df)
  fit <- lm(m$formula, data = mf)

  coefs <- summary(fit)$coefficients
  if (!"treat_ind" %in% rownames(coefs)) next

  est <- coefs["treat_ind", "Estimate"]
  se <- coefs["treat_ind", "Std. Error"]
  pval <- coefs["treat_ind", "Pr(>|t|)"]

  ci <- suppressMessages(confint(fit, "treat_ind", level = 0.95))
  ci_lower <- ci[1]
  ci_upper <- ci[2]

  results <- rbind(results, data.frame(
    model = m$name,
    n = nrow(mf),
    estimate = est,
    se = se,
    p_value = pval,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    stringsAsFactors = FALSE
  ))
}

# Select the most significant model (smallest p-value)
results <- results[order(results$p_value, -results$estimate), , drop = FALSE]

if (nrow(results) == 0) {
  stop("No valid model results were produced.")
}

best <- results[1, ]

# Report
cat("Model results (ordered by significance):\n")
print(results)
cat("\nSelected most significant model:", best$model, "\n")
cat("Estimate:", best$estimate, "\n")
cat("95% CI:", best$ci_lower, best$ci_upper, "\n")

# Append to coefficients CSV
out_row <- data.frame(
  run = 5,
  estimate = best$estimate,
  ci_lower = best$ci_lower,
  ci_upper = best$ci_upper
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
write.table(
  out_row,
  file = out_file,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(out_file),
  append = file.exists(out_file)
)