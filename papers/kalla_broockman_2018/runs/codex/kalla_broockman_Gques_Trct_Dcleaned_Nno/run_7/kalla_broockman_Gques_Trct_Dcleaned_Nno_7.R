# Estimate ATE of pro-Democratic canvassing on post-treatment presidential preference

# Data path (read-only allowed from data directory)
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Load data
nc <- read.delim(data_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up and non-missing treatment/outcome
analysis <- nc[nc$respondent_t1 == 1 & !is.na(nc$treat_ind) & !is.na(nc$t1_potus_fav), ]

# OLS estimate of ATE (difference in means)
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis)

coef_est <- as.numeric(coef(fit)["treat_ind"])
ci <- confint(fit)["treat_ind", ]

# Report to console
cat("ATE estimate (treat_ind):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_row <- data.frame(
  run = 7,
  estimate = coef_est,
  conf_low = ci[1],
  conf_high = ci[2]
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
