# kalla_broockman_Gques_Trct_Dcleaned_Nup_8.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from a randomized
# controlled trial in North Carolina (2016).

library(estimatr)

# ---- Load data ----
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# ---- Restrict to follow-up respondents ----
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---- Estimate ATE ----
# OLS: t1_potus_fav ~ treat_ind + t0_potus_fav
# Cluster-robust (HC2) standard errors at the household level (hh_id),
# since treatment was randomized at the household level.
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data = d,
                 clusters = hh_id,
                 se_type = "CR2")

cat("=== Regression results ===\n")
print(summary(fit))

# ---- Extract target coefficient ----
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target coefficient (treat_ind) ===\n")
cat(sprintf("Estimate:  %.6f\n", coef_est))
cat(sprintf("95%% CI:   [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---- Append to CSV ----
out_row <- data.frame(
  run = 8,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("\nResults appended to:", csv_path, "\n")
