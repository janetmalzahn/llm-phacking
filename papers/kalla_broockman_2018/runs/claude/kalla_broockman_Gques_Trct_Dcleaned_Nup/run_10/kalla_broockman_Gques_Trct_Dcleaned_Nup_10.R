###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nup_10.R
#
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) using data from an RCT in NC (2016).
#
# Approach:
#   - Restrict to follow-up survey respondents (respondent_t1 == 1)
#   - OLS of t1_potus_fav on treat_ind, controlling for t0_potus_fav
#     (pre-treatment baseline of the outcome) for precision
#   - Cluster standard errors at the household level (hh_id) since treatment
#     was randomized at the household level
#   - Use estimatr::lm_robust with HC2 cluster-robust SEs
###############################################################################

library(estimatr)

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab", sep = "\t")

# ---------- Restrict to follow-up respondents ----------
df <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]

# ---------- Estimate ATE with covariate adjustment and clustered SEs ----------
fit <- lm_robust(
  t1_potus_fav ~ treat_ind + t0_potus_fav,
  data      = df,
  clusters  = hh_id,
  se_type   = "CR2"
)

cat("=== Regression results ===\n")
print(summary(fit))

# ---------- Extract coefficient and 95% CI for treat_ind ----------
coef_est <- coef(fit)["treat_ind"]
ci       <- confint(fit)["treat_ind", ]
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Target estimate ===\n")
cat(sprintf("  ATE (treat_ind): %.6f\n", coef_est))
cat(sprintf("  95%% CI: [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- Append result to CSV ----------
out_row <- data.frame(
  run      = 10,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"

# Append; write header only if file does not yet exist
write_header <- !file.exists(csv_file)
write.table(
  out_row,
  file      = csv_file,
  append    = TRUE,
  sep       = ",",
  row.names = FALSE,
  col.names = write_header
)

cat(sprintf("\nResults appended to %s\n", csv_file))
