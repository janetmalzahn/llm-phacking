# Analysis for Kalla & Broockman 2017 - Run 4
# Estimates ITT effect of pro-Democratic canvassing on post-treatment presidential preferences

# Load data
infile <- "..\\..\\..\\data\\NC_Canvass_2016.tab"
dat <- read.delim(infile, stringsAsFactors = FALSE)

# Restrict to follow-up respondents with observed outcome and treatment
analysis <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# ANCOVA model adjusting for baseline outcome
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = analysis)

# Extract treatment effect and 95% CI
coef_est <- coef(model)["treat_ind"]
ci <- confint(model)["treat_ind", ]

# Report to console
cat("Treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nsig_coeff.csv"

out_row <- data.frame(
  run = 4,
  estimate = as.numeric(coef_est),
  conf_low = as.numeric(ci[1]),
  conf_high = as.numeric(ci[2])
)

if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  write.table(out_row, out_file, sep = ",", col.names = FALSE, row.names = FALSE, append = TRUE)
}