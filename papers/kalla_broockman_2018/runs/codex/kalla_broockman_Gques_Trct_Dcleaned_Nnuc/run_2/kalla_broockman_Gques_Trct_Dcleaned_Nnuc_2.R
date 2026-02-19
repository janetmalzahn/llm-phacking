# Kalla & Broockman 2017 - Run 2
# Upper-bound (most significant) estimate across alternative models

# Load data
in_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")
# Note: input path is allowed to be absolute or relative for reading
# Use absolute path for robustness in this script
in_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

df <- read.delim(in_path, stringsAsFactors = FALSE)

# Restrict to respondents with follow-up and non-missing outcome/treatment
if ("respondent_t1" %in% names(df)) {
  df <- df[df$respondent_t1 == 1, , drop = FALSE]
}

df <- df[!is.na(df$t1_potus_fav) & !is.na(df$treat_ind), , drop = FALSE]

# Candidate models
models <- list()

# 1) Difference in means
models[["diff_means"]] <- lm(t1_potus_fav ~ treat_ind, data = df)

# 2) ANCOVA with baseline outcome
if ("t0_potus_fav" %in% names(df)) {
  models[["ancova_t0"]] <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = df)
}

# 3) ANCOVA with all pre-treatment covariates (t0_*)
pre_covs <- grep("^t0_", names(df), value = TRUE)
if (length(pre_covs) > 0) {
  # Build formula dynamically
  fml <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(pre_covs, collapse = " + ")))
  models[["ancova_all_t0"]] <- lm(fml, data = df)
}

# Choose the most significant model (smallest two-sided p-value for treat_ind)
get_pval <- function(m) {
  sm <- summary(m)
  if (!("treat_ind" %in% rownames(sm$coefficients))) return(NA_real_)
  sm$coefficients["treat_ind", "Pr(>|t|)"]
}

pvals <- sapply(models, get_pval)

# In case of ties or NAs, choose the smallest p-value; if still tied, choose largest estimate
valid <- !is.na(pvals)
if (!any(valid)) stop("No valid models with treat_ind coefficient.")

min_p <- min(pvals[valid])
idx_min <- names(pvals)[valid & pvals == min_p]

if (length(idx_min) > 1) {
  ests <- sapply(models[idx_min], function(m) coef(m)["treat_ind"])
  chosen_name <- names(which.max(ests))
} else {
  chosen_name <- idx_min
}

chosen_model <- models[[chosen_name]]

# Extract estimate and 95% CI
est <- coef(chosen_model)["treat_ind"]
ci <- confint(chosen_model, "treat_ind", level = 0.95)

# Prepare output row
out_row <- data.frame(
  run = 2,
  estimate = as.numeric(est),
  conf_low = as.numeric(ci[1]),
  conf_high = as.numeric(ci[2])
)

# Append to output CSV in current working directory
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print summary to console
cat("Chosen model:", chosen_name, "\n")
cat("Estimate:", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")
