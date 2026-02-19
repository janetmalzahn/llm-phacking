# Analysis for kalla_broockman_Gques_Trct_Dcleaned_Nno | Run 1
# Goal: estimate ATE of pro-Democratic canvassing on post-treatment POTUS favorability

# Load data
infile <- "../../../data/NC_Canvass_2016.tab"

# Read tab-delimited data
Dat <- read.delim(infile, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Keep respondents with observed outcome
analysis <- Dat[Dat$respondent_t1 == 1 & !is.na(Dat$t1_potus_fav) & !is.na(Dat$treat_ind), ]

# Simple difference-in-means via OLS (treat_ind is 1 vs 0)
fit <- lm(t1_potus_fav ~ treat_ind, data = analysis)

coef_est <- unname(coef(fit)["treat_ind"])
ci <- confint(fit, "treat_ind", level = 0.95)
conf_low <- unname(ci[1])
conf_high <- unname(ci[2])

# Report coefficient and CI
cat("Estimated treatment effect (treat_ind):", coef_est, "\n")
cat("95% CI:", conf_low, conf_high, "\n")

# Append results to CSV (no header)
out <- data.frame(run = 1, estimate = coef_est, conf_low = conf_low, conf_high = conf_high)
write.table(out, "kalla_broockman_Gques_Trct_Dcleaned_Nno_coeff.csv",
            sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)