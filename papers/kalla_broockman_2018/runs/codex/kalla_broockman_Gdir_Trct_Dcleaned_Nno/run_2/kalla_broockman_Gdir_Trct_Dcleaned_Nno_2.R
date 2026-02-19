# ATE for pro-Democratic canvassing on post-treatment presidential preference
# Input: NC_Canvass_2016.tab

# Read data (tab-delimited)
dat <- read.delim("./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab",
                  stringsAsFactors = FALSE)

# Keep respondents with post-treatment survey completed if indicator present
if ("respondent_t1" %in% names(dat)) {
  dat <- dat[dat$respondent_t1 == 1 & !is.na(dat$t1_potus_fav), ]
} else {
  dat <- dat[!is.na(dat$t1_potus_fav), ]
}

# Estimate ATE via difference in means (OLS with treatment only)
model <- lm(t1_potus_fav ~ treat_ind, data = dat)

coef_est <- unname(coef(model)["treat_ind"])
ci <- suppressMessages(confint(model, "treat_ind", level = 0.95))
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Report in console
cat("Estimated ATE (treat_ind):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_row <- data.frame(run = 2, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

out_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nno_coeff.csv"
if (file.exists(out_file)) {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(out_row, out_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}
