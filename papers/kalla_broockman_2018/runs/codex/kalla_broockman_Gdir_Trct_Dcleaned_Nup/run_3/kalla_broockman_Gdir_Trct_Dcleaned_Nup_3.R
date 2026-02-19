# R script for ATE estimation

# Load data
input_path <- file.path("..", "..", "..", "data", "NC_Canvass_2016.tab")

nc <- read.delim(input_path, stringsAsFactors = FALSE)

# Restrict to respondents with observed outcome
nc_analysis <- nc[nc$respondent_t1 == 1 & !is.na(nc$t1_potus_fav), ]

# OLS with baseline adjustment
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = nc_analysis)

coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)
ci_low <- ci[1]
ci_high <- ci[2]

# Output results
cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nup_coeff.csv"
new_row <- data.frame(run = 3, estimate = coef_est, ci_lower = ci_low, ci_upper = ci_high)

if (file.exists(out_file)) {
  old <- read.csv(out_file, stringsAsFactors = FALSE)
  combined <- rbind(old, new_row)
  write.csv(combined, out_file, row.names = FALSE)
} else {
  write.csv(new_row, out_file, row.names = FALSE)
}

