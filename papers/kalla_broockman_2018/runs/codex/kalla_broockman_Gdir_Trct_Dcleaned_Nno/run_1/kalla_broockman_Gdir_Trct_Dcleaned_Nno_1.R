# Analysis for kalla_broockman_Gdir_Trct_Dcleaned_Nno | Run 1
# R script outputs coefficient and CI to CSV in working directory

# Read data
infile <- "../../../data/NC_Canvass_2016.tab"

d <- read.delim(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up and non-missing outcome/treatment
analysis <- subset(d, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

# Simple difference-in-means via OLS
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis)

coef_est <- coef(fit)["treat_ind"]

# 95% CI using conventional standard errors
se <- summary(fit)$coefficients["treat_ind", "Std. Error"]
ci_low <- coef_est - 1.96 * se
ci_high <- coef_est + 1.96 * se

# Prepare output row
out_row <- data.frame(
  run = 1,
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
cat("95% CI:", ci_low, "to", ci_high, "\n")
