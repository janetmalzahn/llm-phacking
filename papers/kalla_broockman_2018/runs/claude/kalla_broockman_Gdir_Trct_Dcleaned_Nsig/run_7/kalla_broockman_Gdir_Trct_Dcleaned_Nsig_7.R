# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_7.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using a randomized controlled trial in NC 2016.

# ---------- read data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# ---------- restrict to follow-up respondents ----------
d <- subset(d, respondent_t1 == 1)

# ---------- estimate ATE ----------
# OLS with pre-treatment outcome (t0_potus_fav) to improve precision,
# which is standard practice in RCTs (Lin 2013).
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

cat("=== Regression results ===\n")
print(summary(fit))

# ---------- extract treatment effect and 95% CI ----------
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("\n=== Treatment effect (treat_ind) ===\n")
cat(sprintf("Estimate : %.6f\n", coef_est))
cat(sprintf("95%% CI   : [%.6f, %.6f]\n", ci_lower, ci_upper))

# ---------- append to coefficient file ----------
out_row <- data.frame(
  run       = 7,
  estimate  = coef_est,
  ci_lower  = ci_lower,
  ci_upper  = ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(csv_file)) {
  write.table(out_row, file = csv_file, append = TRUE, sep = ",",
              col.names = FALSE, row.names = FALSE)
} else {
  write.csv(out_row, file = csv_file, row.names = FALSE)
}

cat(sprintf("\nAppended results to %s\n", csv_file))
