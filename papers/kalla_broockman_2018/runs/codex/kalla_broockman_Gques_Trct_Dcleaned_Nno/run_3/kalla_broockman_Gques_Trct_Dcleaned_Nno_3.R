# R script for Kalla Broockman 2018 run 3

# Load data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

dat <- read.delim(infile, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# Keep respondents with follow-up and non-missing outcome
analysis <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# Estimate ATE via difference in means (OLS)
model <- lm(t1_potus_fav ~ treat_ind, data = analysis)

coef_est <- coef(model)["treat_ind"]
ci <- confint(model, "treat_ind", level = 0.95)

# Output results
out_row <- data.frame(
  run = 3,
  estimate = as.numeric(coef_est),
  ci_lower = as.numeric(ci[1]),
  ci_upper = as.numeric(ci[2])
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print results for logging
print(out_row)