# kalla_broockman_Gdir_Trct_Dcleaned_Nno_7.R
# Estimate ATE of pro-Democratic canvassing on post-treatment presidential preference

# Read data
# Data location relative to run directory
infile <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")

# Read tab-delimited file
nc <- read.delim(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up survey completed
nc_follow <- subset(nc, respondent_t1 == 1)

# Fit simple difference-in-means via OLS
model <- lm(t1_potus_fav ~ treat_ind, data = nc_follow)

# Extract coefficient and 95% CI for treat_ind
coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Prepare output row
out_row <- data.frame(
  run = 7,
  estimate = as.numeric(coef_est),
  conf_low = as.numeric(ci_low),
  conf_high = as.numeric(ci_high)
)

# Append to CSV (create if not exists)
outfile <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(outfile)) {
  existing <- read.csv(outfile, stringsAsFactors = FALSE)
  combined <- rbind(existing, out_row)
  write.csv(combined, outfile, row.names = FALSE)
} else {
  write.csv(out_row, outfile, row.names = FALSE)
}

# Print results for log
cat("ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
