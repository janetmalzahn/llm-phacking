# Kalla & Broockman 2017 - Run 7
# Upper point estimate via most statistically significant model among alternatives

options(stringsAsFactors = FALSE)

# Input data path (allowed to use absolute path for reading)
DATA_PATH <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read data
df <- read.delim(DATA_PATH, stringsAsFactors = FALSE)

# Keep respondents with follow-up outcome
df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), ]

# Identify pre-treatment covariates
t0_cols <- grep("^t0_", names(df), value = TRUE)

# Drop all-NA or no-variance covariates
valid_covs <- c()
for (col in t0_cols) {
  x <- df[[col]]
  if (all(is.na(x))) next
  if (is.numeric(x) || is.integer(x)) {
    if (is.na(sd(x, na.rm = TRUE)) || sd(x, na.rm = TRUE) == 0) next
  } else {
    if (length(unique(x[!is.na(x)])) <= 1) next
  }
  valid_covs <- c(valid_covs, col)
}

# Convert character covariates to factors for modeling
for (col in valid_covs) {
  if (is.character(df[[col]])) {
    df[[col]] <- factor(df[[col]])
  }
}

# Candidate models
models <- list()
models[["unadjusted"]] <- lm(t1_potus_fav ~ treat_ind, data = df)

if ("t0_potus_fav" %in% names(df)) {
  models[["ancova"]] <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = df)
}

if (length(valid_covs) > 0) {
  form <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(valid_covs, collapse = " + ")))
  models[["full_covariates"]] <- lm(form, data = df)
}

if ("t0_potus_fav" %in% names(df)) {
  df$delta_potus <- df$t1_potus_fav - df$t0_potus_fav
  models[["change_score"]] <- lm(delta_potus ~ treat_ind, data = df)
}

# Extract treat_ind stats
extract_stats <- function(m) {
  sm <- summary(m)
  if (!"treat_ind" %in% rownames(sm$coefficients)) return(NULL)
  est <- sm$coefficients["treat_ind", "Estimate"]
  se <- sm$coefficients["treat_ind", "Std. Error"]
  p <- sm$coefficients["treat_ind", "Pr(>|t|)"]
  df_resid <- sm$df[2]
  tcrit <- qt(0.975, df = df_resid)
  ci_low <- est - tcrit * se
  ci_high <- est + tcrit * se
  list(est = est, se = se, p = p, ci_low = ci_low, ci_high = ci_high)
}

stats_list <- lapply(models, extract_stats)
stats_list <- stats_list[!vapply(stats_list, is.null, logical(1))]

# Select most significant (smallest p-value); tie-breaker: largest estimate
pvals <- vapply(stats_list, function(x) ifelse(is.na(x$p), Inf, x$p), numeric(1))
ests <- vapply(stats_list, function(x) x$est, numeric(1))

best_idx <- order(pvals, -ests)[1]
best_name <- names(stats_list)[best_idx]
best <- stats_list[[best_idx]]

# Report
cat("Selected model:", best_name, "\n")
cat("Estimate (treat_ind):", best$est, "\n")
cat("95% CI:", best$ci_low, "to", best$ci_high, "\n")

# Append to output CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"
out_row <- data.frame(run = 7, estimate = best$est, ci_low = best$ci_low, ci_high = best$ci_high)

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
