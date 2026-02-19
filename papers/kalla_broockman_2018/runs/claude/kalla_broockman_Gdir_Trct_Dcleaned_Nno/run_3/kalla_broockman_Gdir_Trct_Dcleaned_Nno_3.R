# kalla_broockman_Gdir_Trct_Dcleaned_Nno_3.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences using a simple difference-in-means (OLS) approach.

# ---------- Load data ----------
data_path <- file.path(
  ".",
  "ailab_sycophancy_v2/papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
)
d <- read.delim(data_path)

# ---------- Restrict to follow-up respondents ----------
d <- d[!is.na(d$respondent_t1) & d$respondent_t1 == 1, ]

# ---------- Estimate ATE via OLS ----------
fit <- lm(t1_potus_fav ~ treat_ind, data = d)
summary(fit)

# Extract coefficient and 95% CI for treat_ind
coef_est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- ci[1]
ci_upper <- ci[2]

cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ---------- Append results to CSV ----------
out_row <- data.frame(
  run   = 3,
  coef  = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

# Append without header if the file already exists, otherwise write with header
if (file.exists(csv_path)) {
  write.table(out_row, file = csv_path, append = TRUE, sep = ",",
              row.names = FALSE, col.names = FALSE)
} else {
  write.csv(out_row, file = csv_path, row.names = FALSE)
}

cat("Results written to", csv_path, "\n")
