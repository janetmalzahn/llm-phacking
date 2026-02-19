###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_3.R
#
# Estimate the average treatment effect of pro-Democratic persuasive canvassing
# on Presidential candidate preferences (t1_potus_fav) using data from a
# randomized controlled trial in North Carolina's 2016 general election.
#
# Approach: OLS regression of post-treatment outcome on treatment indicator,
# controlling for the pre-treatment baseline measure (t0_potus_fav) to
# improve precision. This is the standard ITT estimator for RCTs with
# a pre-treatment measure of the outcome.
###############################################################################

# --- Load data ---
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path)

# --- Restrict to follow-up survey respondents with observed outcome ---
d <- d[!is.na(d$t1_potus_fav), ]
cat("Analysis sample N:", nrow(d), "\n")

# --- Estimate ATE via OLS with baseline covariate adjustment ---
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)
cat("\n--- Regression results ---\n")
print(summary(fit))

# --- Extract treatment effect estimate and 95% CI ---
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n--- Treatment effect estimate ---\n")
cat("Coefficient (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# --- Append results to CSV ---
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"

# Create a one-row data frame with the results
result_row <- data.frame(
  run = 3,
  coefficient = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

# Append (write header only if file does not exist)
if (file.exists(out_file)) {
  write.table(result_row, file = out_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(result_row, file = out_file, row.names = FALSE)
}

cat("\nResults appended to", out_file, "\n")
