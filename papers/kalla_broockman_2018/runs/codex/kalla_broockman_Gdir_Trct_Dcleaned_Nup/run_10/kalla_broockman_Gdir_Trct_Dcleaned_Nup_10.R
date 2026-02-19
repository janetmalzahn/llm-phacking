# ATE estimation for NC canvass 2016
# Run: kalla_broockman_Gdir_Trct_Dcleaned_Nup | 10

options(stringsAsFactors = FALSE)

# Load data
data_path <- "../../../data/NC_Canvass_2016.tab"
df <- read.delim(data_path, header = TRUE, sep = "\t")

# Keep respondents with post-treatment outcome observed
analysis_df <- df[df$respondent_t1 == 1 & !is.na(df$t1_potus_fav), , drop = FALSE]

# Build covariate list (all pre-treatment covariates)
t0_covars <- grep("^t0_", names(analysis_df), value = TRUE)

# Construct formula
rhs_terms <- c("treat_ind", t0_covars)
rhs_terms <- unique(rhs_terms)
form <- as.formula(paste("t1_potus_fav ~", paste(rhs_terms, collapse = " + ")))

# Fit OLS
fit <- lm(form, data = analysis_df)

# Robust SEs (cluster by household if possible)
use_cluster <- !is.null(analysis_df$hh_id)

coef_name <- "treat_ind"
coef_est <- as.numeric(coef(fit)[coef_name])

se <- NA_real_
df_denom <- NA_real_

if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  if (use_cluster) {
    # Cluster-robust (CR1) by household
    vc <- sandwich::vcovCL(fit, cluster = analysis_df$hh_id, type = "HC1")
    se <- sqrt(diag(vc))[coef_name]
    n_clusters <- length(unique(analysis_df$hh_id))
    df_denom <- max(1, n_clusters - 1)
  } else {
    vc <- sandwich::vcovHC(fit, type = "HC2")
    se <- sqrt(diag(vc))[coef_name]
    df_denom <- fit$df.residual
  }
} else {
  # Fallback: conventional SEs
  se <- summary(fit)$coefficients[coef_name, "Std. Error"]
  df_denom <- fit$df.residual
}

alpha <- 0.05
crit <- qt(1 - alpha/2, df = df_denom)
ci_low <- coef_est - crit * se
ci_high <- coef_est + crit * se

# Report
cat("ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results
out_row <- data.frame(
  run = 10,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, file = out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, file = out_file, sep = ",", row.names = FALSE, col.names = TRUE)
}
