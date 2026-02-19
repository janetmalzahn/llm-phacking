# kalla_broockman_Gdir_Trct_Dcleaned_Nsig_7.R

# Read data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

dat <- read.table(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Restrict to respondents with follow-up and observed outcome
analysis_dat <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# Primary model: ANCOVA with baseline outcome
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis_dat)

# Extract estimate and 95% CI for treatment
est <- coef(fit)["treat_ind"]
ci <- confint(fit)["treat_ind", ]

# Report to console
cat("Treatment effect estimate (treat_ind):", est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 7, estimate = est, ci_low = ci[1], ci_high = ci[2])

if (file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}