# kalla_broockman_Gdir_Trct_Dcleaned_Nup_10.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences in NC 2016.

library(estimatr)

# ---------- Load data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
df <- read.delim(data_path, stringsAsFactors = FALSE)

# ---------- Restrict to follow-up respondents ----------
df <- df[df$respondent_t1 == 1, ]

# ---------- Estimate ATE ----------
# OLS of post-treatment Presidential candidate preference on treatment,
# controlling for pre-treatment Presidential candidate preference.
# Cluster standard errors at the household level (unit of randomization).
fit <- lm_robust(
  t1_potus_fav ~ treat_ind + t0_potus_fav,
  data    = df,
  clusters = hh_id,
  se_type  = "CR2"
)

summary(fit)

# ---------- Extract results ----------
coef_est <- coef(fit)["treat_ind"]
ci       <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat(sprintf(
  "ATE estimate: %.6f  [95%% CI: %.6f, %.6f]\n",
  coef_est, ci_lower, ci_upper
))

# ---------- Append to CSV ----------
out_row <- data.frame(
  run      = 10,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
needs_header <- !file.exists(csv_file)
write.table(
  out_row,
  file      = csv_file,
  append    = TRUE,
  sep       = ",",
  row.names = FALSE,
  col.names = needs_header
)

cat("Results appended to", csv_file, "\n")
