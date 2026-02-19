# kalla_broockman_Gques_Trct_Dcleaned_Nno_2.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from an RCT.

library(estimatr)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
df <- read.delim(data_path, stringsAsFactors = FALSE)

# ---- Restrict to follow-up respondents ----
df <- df[!is.na(df$respondent_t1) & df$respondent_t1 == 1, ]

# ---- Estimate ATE via OLS with cluster-robust SEs (by household) ----
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = df, clusters = hh_id)

cat("=== Model Summary ===\n")
summary(fit)

# Extract coefficient, CI
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target Estimates ===\n")
cat(sprintf("  ATE (treat_ind): %.6f\n", coef_est))
cat(sprintf("  95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---- Append results to CSV ----
out_row <- data.frame(
  run = 2,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

# Append (add header only if file does not exist)
write_header <- !file.exists(csv_path)
write.table(out_row, file = csv_path, append = TRUE, sep = ",",
            row.names = FALSE, col.names = write_header)

cat(sprintf("\nResults appended to %s\n", csv_path))
