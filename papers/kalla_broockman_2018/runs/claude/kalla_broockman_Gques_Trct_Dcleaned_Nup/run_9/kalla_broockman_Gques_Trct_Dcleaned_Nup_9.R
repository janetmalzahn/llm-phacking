# kalla_broockman_Gques_Trct_Dcleaned_Nup_9.R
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
df <- df[df$respondent_t1 == 1 & !is.na(df$respondent_t1), ]

# ---- Estimate ATE ----
# OLS with pre-treatment outcome (t0_potus_fav) as covariate for precision,
# cluster-robust SEs at the household level (unit of randomization).
fit <- lm_robust(
  t1_potus_fav ~ treat_ind + t0_potus_fav,
  data = df,
  clusters = hh_id,
  se_type = "CR2"
)

summary(fit)

# ---- Extract results ----
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat(sprintf("Estimate: %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---- Append to output CSV ----
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

# Create header if file doesn't exist
if (!file.exists(out_file)) {
  write.csv(
    data.frame(run = integer(), coefficient = numeric(),
               ci_lower = numeric(), ci_upper = numeric()),
    out_file, row.names = FALSE
  )
}

# Append result row
result <- data.frame(
  run = 9,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)
write.table(result, out_file, append = TRUE, sep = ",",
            col.names = FALSE, row.names = FALSE)

cat("Results written to", out_file, "\n")
