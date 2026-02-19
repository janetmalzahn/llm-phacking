# kalla_broockman_Gques_Trct_Dcleaned_Nno_1.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from NC_Canvass_2016.

library(estimatr)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
df <- read.delim(data_path, stringsAsFactors = FALSE)

# ---- Restrict to follow-up respondents with observed outcome ----
df <- df[!is.na(df$respondent_t1) & df$respondent_t1 == 1, ]
df <- df[!is.na(df$t1_potus_fav), ]

cat("N follow-up respondents with outcome:", nrow(df), "\n")
cat("N treated:", sum(df$treat_ind == 1), "\n")
cat("N placebo:", sum(df$treat_ind == 0), "\n")

# ---- Estimate ATE via OLS with HC2 robust SEs clustered by household ----
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = df, clusters = hh_id,
                 se_type = "CR2")

cat("\n--- OLS with cluster-robust (CR2) SEs ---\n")
summary(fit)

# Extract coefficient and 95% CI for treat_ind
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\nEstimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---- Append results to CSV ----
out_row <- data.frame(
  run   = 1,
  coeff = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}

cat("\nResults appended to", csv_file, "\n")
