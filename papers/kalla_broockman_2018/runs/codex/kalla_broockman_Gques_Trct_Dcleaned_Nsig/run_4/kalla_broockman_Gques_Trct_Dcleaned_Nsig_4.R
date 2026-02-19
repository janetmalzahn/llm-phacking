# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nsig run 4
# Task: Estimate ATE of pro-Democratic canvassing on post-treatment candidate preference

# Read data (tab-delimited)
Dat <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab",
                  header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with follow-up and non-missing outcome
Dat_anal <- Dat[Dat$respondent_t1 == 1 & !is.na(Dat$t1_potus_fav) & !is.na(Dat$treat_ind), ]

# Difference in means (treatment - control)
# t.test with 0/1 treat_ind uses group means; difference = mean(1) - mean(0)
res <- t.test(t1_potus_fav ~ treat_ind, data = Dat_anal)

ate <- unname(diff(res$estimate))
ci_low <- res$conf.int[1]
ci_high <- res$conf.int[2]

# Print results
cat("ATE (treat - control):", ate, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append to coefficients CSV
out_row <- data.frame(run = 4, coef = ate, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gques_Trct_Dcleaned_Nsig_coeff.csv"
if (file.exists(out_file)) {
  existing <- read.csv(out_file, stringsAsFactors = FALSE)
  updated <- rbind(existing, out_row)
  write.csv(updated, out_file, row.names = FALSE)
} else {
  write.csv(out_row, out_file, row.names = FALSE)
}
