# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_6.R
# Estimate ATE of canvassing on post-treatment presidential preference

# Read data
input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Use read.delim for .tab
raw <- read.delim(input_path, stringsAsFactors = FALSE)

# Keep respondents who completed follow-up
if (!"respondent_t1" %in% names(raw)) {
  stop("respondent_t1 not found in data")
}

dat <- raw[raw$respondent_t1 == 1, ]

# Check required variables
required_vars <- c("t1_potus_fav", "treat_ind", "t0_potus_fav")
missing_vars <- setdiff(required_vars, names(dat))
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse=", ")))
}

# Fit ANCOVA model for precision
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = dat)

# Extract coefficient and 95% CI for treat_ind
coef_est <- unname(coef(fit)["treat_ind"])
ci <- confint(fit, "treat_ind", level = 0.95)
ci_lower <- unname(ci[1])
ci_upper <- unname(ci[2])

# Print results
cat("Treatment effect (treat_ind) estimate:", coef_est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_row <- data.frame(
  run = 6,
  estimate = coef_est,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep=",", row.names=FALSE, col.names=FALSE, append=TRUE)
} else {
  write.table(out_row, out_file, sep=",", row.names=FALSE, col.names=TRUE, append=FALSE)
}
