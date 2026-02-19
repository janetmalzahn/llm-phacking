# kalla_broockman_Gques_Trct_Dcleaned_Nno_10.R

# Read data
infile <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

dat <- read.delim(infile, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# Keep respondents with post-treatment survey and non-missing outcome/treatment
analysis_dat <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav) & !is.na(dat$treat_ind), ]

# Difference-in-means via OLS
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis_dat)

est <- unname(coef(fit)["treat_ind"])
ci <- confint(fit, "treat_ind", level = 0.95)

# Output row
out <- data.frame(
  run = 10,
  estimate = est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print estimate and CI
print(out)
