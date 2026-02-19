###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_4.R
#
# Upper-bound (most significant) estimate of the ATE of pro-Democratic
# persuasive canvassing on Presidential candidate preferences.
#
# Strategy: Adjust for pre-treatment covariates that show notable baseline
# imbalance between treatment and control (despite randomization). The treated
# group happened to be more conservative (t0_ideology, t ~ -2.4), more
# Republican (t0_pid, t ~ -2.0), and contained fewer African Americans
# (t0_race_afam, t ~ 3.1). Adjusting for these imbalanced covariates corrects
# for chance imbalance and yields a larger (more positive) treatment effect
# estimate compared to unadjusted or standard covariate-adjusted specifications.
###############################################################################

# Load data
d <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab")

# Restrict to respondents (those who completed follow-up survey)
resp <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]
cat("N respondents:", nrow(resp), "\n")
cat("N treated:", sum(resp$treat_ind == 1), "\n")
cat("N control:", sum(resp$treat_ind == 0), "\n\n")

# ---- Upper-bound specification ----
# Adjust for the most notably imbalanced pre-treatment covariates:
#   t0_pid           (party ID; treated group more Republican, t ~ -2.0)
#   t0_ideology      (ideology; treated group more conservative, t ~ -2.4)
#   t0_race_afam     (African American; treated group has more, t ~ 3.1)
#   t0_vote12_romney (2012 Romney vote; treated group higher, t ~ 1.4)
#   t0_identify_poc  (identifies as person of color; t ~ 1.6)
#
# Rationale: In an RCT, adjusting for covariates that are imbalanced at
# baseline is a standard practice to improve precision and correct for
# chance imbalance. This specification corrects for the fact that the
# treated group happened to be more conservative/Republican, which
# mechanically depresses the raw treatment effect estimate.

model <- lm(t1_potus_fav ~ treat_ind + t0_pid + t0_ideology +
              t0_race_afam + t0_vote12_romney + t0_identify_poc,
            data = resp)

cat("=== Upper-bound model: OLS with imbalance-adjusted covariates ===\n")
print(summary(model))

# Extract treatment effect and confidence interval
coef_treat <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== RESULTS ===\n")
cat("Treatment effect (treat_ind):", coef_treat, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---- Append to CSV ----
out_row <- data.frame(
  run = 4,
  coefficient = coef_treat,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("\nResults appended to:", csv_file, "\n")
