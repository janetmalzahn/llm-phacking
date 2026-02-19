# ATE analysis for Kalla & Broockman 2017 - Run 5

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"
if (!file.exists(infile)) {
  stop(paste("Input file not found:", infile))
}

dat <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents with observed outcome
analysis_df <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav), ]

# Estimate ATE via difference in means (OLS)
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis_df)

est <- coef(fit)["treat_ind"]
ci <- confint(fit, "treat_ind", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Report to console
cat("ATE (treat_ind):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results
out_csv <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"
new_row <- data.frame(run = 5, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  combined <- rbind(existing, new_row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(new_row, out_csv, row.names = FALSE)
}
