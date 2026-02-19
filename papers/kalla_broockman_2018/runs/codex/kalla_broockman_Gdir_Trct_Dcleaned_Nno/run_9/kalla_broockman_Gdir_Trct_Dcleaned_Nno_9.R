# Kalla & Broockman 2017 - Run 9
# ATE of persuasive canvassing on post-treatment presidential preferences

rm(list = ls())

# Input data path (allowed location)
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"

# Read data (tab-delimited)
Dat <- read.delim(data_path, stringsAsFactors = FALSE)

# Keep respondents with follow-up outcome observed
Dat_t1 <- subset(Dat, respondent_t1 == 1 & !is.na(t1_potus_fav))

# Estimate ATE via difference-in-means (OLS)
fit <- lm(t1_potus_fav ~ treat_ind, data = Dat_t1)

est <- unname(coef(fit)["treat_ind"])
ci <- confint(fit, "treat_ind", level = 0.95)

out_row <- data.frame(
  run = 9,
  estimate = est,
  conf_low = ci[1],
  conf_high = ci[2]
)

# Append to output CSV in current working directory
out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"

if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print estimate and CI
print(summary(fit))
print(out_row)
