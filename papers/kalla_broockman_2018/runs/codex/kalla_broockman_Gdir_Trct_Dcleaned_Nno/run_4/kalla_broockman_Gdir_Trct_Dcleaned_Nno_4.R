# ATE of persuasive canvassing on post-treatment presidential preference
# Run: 4

options(stringsAsFactors = FALSE)

# Load data
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

if (!file.exists(input_path)) {
  stop("Input data file not found: ", input_path)
}

df <- read.delim(input_path, sep = "\t", stringsAsFactors = FALSE)

# Restrict to respondents with observed outcome
analysis_df <- subset(df, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

if (nrow(analysis_df) == 0) {
  stop("No observations available after filtering for respondent_t1 and non-missing outcome/treatment.")
}

# Simple difference-in-means via OLS
model <- lm(t1_potus_fav ~ treat_ind, data = analysis_df)
coef_est <- unname(coef(model)["treat_ind"])
se_est <- unname(summary(model)$coef["treat_ind", "Std. Error"])

df_resid <- model$df.residual
crit <- qt(0.975, df = df_resid)
ci_lower <- coef_est - crit * se_est
ci_upper <- coef_est + crit * se_est

# Report
cat("ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(
  run = 4,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (file.exists(out_file)) {
  existing <- tryCatch(read.csv(out_file, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(existing)) {
    combined <- rbind(existing, new_row)
    write.csv(combined, out_file, row.names = FALSE)
  } else {
    write.csv(new_row, out_file, row.names = FALSE)
  }
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}