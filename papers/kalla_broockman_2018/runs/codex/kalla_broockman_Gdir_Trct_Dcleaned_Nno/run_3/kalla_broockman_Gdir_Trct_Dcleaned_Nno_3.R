# Estimate ATE of pro-Democratic canvassing on post-treatment presidential preference

input_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read data
dat <- read.delim(input_path, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# Keep respondents with post-treatment outcome observed
analysis <- subset(dat, respondent_t1 == 1 & !is.na(t1_potus_fav))

# Simple difference-in-means via OLS
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis)
coef_est <- unname(coef(fit)["treat_ind"])
ci <- confint(fit, "treat_ind", level = 0.95)
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Prepare output row
out_row <- data.frame(
  run = 3,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}

# Print key results
cat("ATE estimate (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
