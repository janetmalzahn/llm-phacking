# Analysis for Kalla & Broockman 2017 replication run 5
# Estimate ATE of persuasive canvassing on post-treatment presidential preference

options(stringsAsFactors = FALSE)

# Read data (allowed absolute path for input)
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
dat <- read.delim(data_path, sep = "\t", header = TRUE)

# Keep respondents who completed follow-up and have non-missing outcome
analysis_dat <- subset(dat, respondent_t1 == 1 & !is.na(t1_potus_fav))

# ANCOVA model: post-treatment outcome on treatment and baseline outcome
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_dat)

# HC2 robust variance estimator (manual, avoids extra packages)
X <- model.matrix(fit)
u <- resid(fit)
h <- hatvalues(fit)
# Prevent division by zero in rare cases
adj <- pmax(1 - h, .Machine$double.eps)
meat <- t(X) %*% (X * (u^2 / adj))
bread <- solve(t(X) %*% X)
vcov_hc2 <- bread %*% meat %*% bread
se_hc2 <- sqrt(diag(vcov_hc2))

# Extract treatment effect and 95% CI
coef_est <- coef(fit)["treat_ind"]
se_est <- se_hc2["treat_ind"]
df_resid <- nrow(X) - ncol(X)
crit <- qt(0.975, df = df_resid)
ci_low <- coef_est - crit * se_est
ci_high <- coef_est + crit * se_est

# Report result
cat("ATE (treat_ind) estimate:", coef_est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append results to CSV in current working directory
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(
  run = 5,
  estimate = coef_est,
  conf_low = ci_low,
  conf_high = ci_high
)

if (file.exists(out_file)) {
  existing <- read.csv(out_file)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}
