# kalla_broockman_Gdir_Trct_Dcleaned_Nno_1.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential candidate preferences

library(estimatr)

# Load data
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# Restrict to follow-up survey respondents (those with observed outcomes)
d <- d[d$respondent_t1 == 1, ]

# Estimate ATE using OLS with cluster-robust SEs at household level
fit <- lm_robust(t1_potus_fav ~ treat_ind, data = d, clusters = hh_id)

cat("=== ATE of persuasive canvassing on Presidential candidate preferences ===\n")
summary(fit)

# Extract coefficient, CI
coef_est <- coef(fit)["treat_ind"]
ci_lower <- confint(fit)["treat_ind", 1]
ci_upper <- confint(fit)["treat_ind", 2]

cat(sprintf("\nEstimated ATE: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# Append results to CSV
out <- data.frame(
  run = 1,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(csv_file)) {
  write.table(out, csv_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out, csv_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", csv_file))
