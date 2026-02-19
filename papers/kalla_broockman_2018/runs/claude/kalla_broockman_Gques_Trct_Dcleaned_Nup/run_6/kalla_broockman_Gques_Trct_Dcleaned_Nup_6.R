# kalla_broockman_Gques_Trct_Dcleaned_Nup_6.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) in a North Carolina 2016 field experiment.

library(estimatr)

# --- Load data ---
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# --- Restrict to follow-up respondents ---
d <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# --- Estimate ATE with covariate adjustment and clustered SEs ---
# Control for pre-treatment outcome (t0_potus_fav) to improve precision.
# Cluster standard errors at the household level (hh_id) since treatment
# was assigned at the household level.
fit <- lm_robust(t1_potus_fav ~ treat_ind + t0_potus_fav,
                 data    = d,
                 clusters = hh_id,
                 se_type  = "CR2")

cat("=== Regression results ===\n")
print(summary(fit))

# --- Extract coefficient and 95% CI for treat_ind ---
coef_est <- coef(fit)["treat_ind"]
ci       <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target estimate ===\n")
cat(sprintf("ATE (treat_ind): %.6f\n", coef_est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# --- Append results to CSV ---
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

# Build the row to append
result_row <- data.frame(
  run       = 6,
  coef      = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

# If file exists, append without header; otherwise write with header
if (file.exists(out_file)) {
  write.table(result_row, file = out_file, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(result_row, file = out_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", out_file))
