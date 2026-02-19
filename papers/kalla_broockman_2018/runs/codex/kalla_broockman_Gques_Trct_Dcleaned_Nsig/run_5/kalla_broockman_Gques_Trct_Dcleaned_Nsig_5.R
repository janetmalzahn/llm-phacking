# R script for Kalla & Broockman 2017 NC canvass analysis (run 5)

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

dat <- read.delim(infile, stringsAsFactors = FALSE)

# Keep respondents who completed follow-up and have outcome + treatment
analysis <- subset(dat, respondent_t1 == 1 & !is.na(t1_potus_fav) & !is.na(treat_ind))

# Primary model: OLS with baseline outcome adjustment (improves precision)
# If baseline outcome is missing, drop those rows for this model
analysis_adj <- subset(analysis, !is.na(t0_potus_fav))

if (nrow(analysis_adj) == 0) {
  stop("No complete cases for adjusted model (t0_potus_fav missing).")
}

model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_adj)

# Extract treatment effect and 95% CI
coef_est <- unname(coef(model)["treat_ind"])
ci <- unname(confint(model)["treat_ind", ])
ci_low <- ci[1]
ci_high <- ci[2]

# Report to console
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_row <- data.frame(run_id = 5, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
}
