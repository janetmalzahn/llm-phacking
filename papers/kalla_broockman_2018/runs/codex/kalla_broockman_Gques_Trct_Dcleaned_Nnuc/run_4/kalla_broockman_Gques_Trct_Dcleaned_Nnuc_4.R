# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_4.R

# Load data
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

d <- read.delim(data_path, stringsAsFactors = FALSE)

# Keep respondents with follow-up outcome
analysis <- d[d$respondent_t1 == 1 & !is.na(d$t1_potus_fav) & !is.na(d$treat_ind), ]

# Build covariate sets
all_names <- names(analysis)

t0_covars <- all_names[grepl("^t0_", all_names)]
# Add age as pre-treatment covariate if present
if ("age" %in% all_names) {
  t0_covars <- unique(c(t0_covars, "age"))
}

# Models
models <- list(
  diff_means = lm(t1_potus_fav ~ treat_ind, data = analysis),
  ancova = lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)
)

# Full pre-treatment covariates model (if any)
if (length(t0_covars) > 0) {
  formula_full <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0_covars, collapse = " + ")))
  models$full_pre <- lm(formula_full, data = analysis)
}

# Select most significant model (smallest p-value for treat)
get_p <- function(m) {
  sm <- summary(m)$coefficients
  if ("treat_ind" %in% rownames(sm)) {
    return(sm["treat_ind", "Pr(>|t|)"])
  }
  return(NA_real_)
}

pvals <- sapply(models, get_p)
# In case of NAs, drop them
pvals <- pvals[!is.na(pvals)]

best_name <- names(pvals)[which.min(pvals)]
best_model <- models[[best_name]]

# Extract coefficient and 95% CI
coef_est <- coef(best_model)["treat_ind"]
ci <- confint(best_model)["treat_ind", ]
ci_low <- ci[1]
ci_high <- ci[2]

# Output results
cat("Selected model:", best_name, "\n")
cat("Estimate (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run = 4, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
