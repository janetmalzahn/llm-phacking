# R script for run 5
# Analysis: ITT with baseline covariate adjustment among respondents with follow-up

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"

dat <- read.delim(infile, sep = "\t", stringsAsFactors = FALSE)

# Keep follow-up respondents and complete cases for outcome/treatment/baseline outcome
analysis <- subset(dat, respondent_t1 == 1)
analysis <- analysis[!is.na(analysis$t1_potus_fav) & !is.na(analysis$treat_ind) & !is.na(analysis$t0_potus_fav), ]

# Fit OLS with baseline covariate adjustment
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)

# Extract treatment effect and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model)["treat_ind", ]

# Report to console
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results
out_row <- data.frame(run = 5, coef = coef_est, ci_low = ci[1], ci_high = ci[2])

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"

if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}