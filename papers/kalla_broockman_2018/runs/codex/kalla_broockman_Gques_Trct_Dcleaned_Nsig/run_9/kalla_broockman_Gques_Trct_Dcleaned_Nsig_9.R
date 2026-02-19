# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nsig run 9
# Estimate ATE of pro-Democratic canvassing on post-treatment POTUS preference

# Read data (tab-delimited)
data_path <- "../../../data/NC_Canvass_2016.tab"
d <- read.delim(data_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with post-treatment outcome observed
d <- subset(d, respondent_t1 == 1 & !is.na(t1_potus_fav))

# Regression-adjusted ATE (includes baseline preference for precision)
model <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

# Extract coefficient and 95% CI
est <- unname(coef(model)["treat_ind"])
se <- summary(model)$coefficients["treat_ind", "Std. Error"]
df <- model$df.residual
tcrit <- qt(0.975, df)
ci_low <- est - tcrit * se
ci_high <- est + tcrit * se

cat("ATE estimate (treat_ind):", est, "\n")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append results to CSV
out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
out_row <- data.frame(run = 9, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (!file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
