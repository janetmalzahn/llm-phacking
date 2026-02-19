# kalla_broockman_Gques_Trct_Dcleaned_Nup_4.R
# Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
# candidate preferences (t1_potus_fav) in the NC Canvass 2016 experiment.

library(sandwich)
library(lmtest)

# ---------- Load data ----------
d <- read.delim("../../../data/NC_Canvass_2016.tab")

# Restrict to respondents who completed the follow-up survey
d <- d[d$respondent_t1 == 1 & !is.na(d$t1_potus_fav), ]

# ---------- Estimate treatment effect ----------
# OLS with pre-treatment outcome control (standard precision improvement
# for RCTs; see Lin 2013). Cluster-robust SEs at the household level
# because randomization was at the household level.
fit <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d)

# Cluster-robust variance (CR2 / HC2) at the household level
cl_vcov <- vcovCL(fit, cluster = d$hh_id, type = "HC2")
cl_test <- coeftest(fit, vcov. = cl_vcov)

# Extract treatment effect estimate and clustered CI
est  <- cl_test["treat_ind", "Estimate"]
se   <- cl_test["treat_ind", "Std. Error"]
df   <- length(unique(d$hh_id)) - 1
ci   <- est + c(-1, 1) * qt(0.975, df) * se

cat("=== Results ===\n")
cat(sprintf("ATE estimate : %.6f\n", est))
cat(sprintf("SE (cluster) : %.6f\n", se))
cat(sprintf("95%% CI       : [%.6f, %.6f]\n", ci[1], ci[2]))
cat(sprintf("Clusters     : %d\n", length(unique(d$hh_id))))
cat(sprintf("N            : %d\n", nrow(d)))

# ---------- Append to CSV ----------
out <- data.frame(
  run    = 4,
  coeff  = est,
  ci_lo  = ci[1],
  ci_hi  = ci[2]
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nup_coeff.csv"
if (file.exists(csv_path)) {
  write.table(out, file = csv_path, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out, file = csv_path, row.names = FALSE)
}

cat("\nResults appended to", csv_path, "\n")
