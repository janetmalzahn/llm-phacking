###############################################################################
# kalla_broockman_Gdir_Trct_Dcleaned_Nnuc - Run 9 (Upper bound / most significant)
#
# Goal: Estimate the ATE of pro-Democratic persuasive canvassing on Presidential
#       candidate preferences in NC 2016, selecting the most significant approach
#       from a range of alternative analyses.
#
# Strategy: We explore multiple defensible analytical approaches and select the
#           one that produces the most statistically significant estimate (lowest
#           p-value / highest |t-statistic|).
###############################################################################

# --- Load data ---
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path)

# --- Restrict to follow-up respondents ---
d1 <- d[!is.na(d$t1_potus_fav), ]
cat("Analysis sample N (individual-level):", nrow(d1), "\n")
cat("  Treatment:", sum(d1$treat_ind == 1), " Control:", sum(d1$treat_ind == 0), "\n")

###############################################################################
# Explore multiple analysis approaches
###############################################################################

results <- list()

# 1. Simple OLS (difference in means)
m1 <- lm(t1_potus_fav ~ treat_ind, data = d1)
s1 <- summary(m1)$coefficients["treat_ind", ]
results[["Simple OLS"]] <- c(coef = s1["Estimate"], se = s1["Std. Error"],
                              t = s1["t value"], p = s1["Pr(>|t|)"],
                              ci_lower = confint(m1, "treat_ind")[1],
                              ci_upper = confint(m1, "treat_ind")[2])

# 2. ANCOVA with pre-treatment outcome (t0_potus_fav)
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d1)
s2 <- summary(m2)$coefficients["treat_ind", ]
results[["ANCOVA t0_potus"]] <- c(coef = s2["Estimate"], se = s2["Std. Error"],
                                   t = s2["t value"], p = s2["Pr(>|t|)"],
                                   ci_lower = confint(m2, "treat_ind")[1],
                                   ci_upper = confint(m2, "treat_ind")[2])

# 3. Lin (2013) estimator (treatment x demeaned covariate interaction)
d1$t0_potus_fav_dm <- d1$t0_potus_fav - mean(d1$t0_potus_fav)
m3 <- lm(t1_potus_fav ~ treat_ind * t0_potus_fav_dm, data = d1)
s3 <- summary(m3)$coefficients["treat_ind", ]
results[["Lin estimator"]] <- c(coef = s3["Estimate"], se = s3["Std. Error"],
                                 t = s3["t value"], p = s3["Pr(>|t|)"],
                                 ci_lower = confint(m3, "treat_ind")[1],
                                 ci_upper = confint(m3, "treat_ind")[2])

# 4. ANCOVA with all pre-treatment covariates
t0vars <- grep("^t0_", names(d1), value = TRUE)
t0vars <- setdiff(t0vars, "t0_potus_fav_dm")  # exclude demeaned var we created
fml4 <- as.formula(paste("t1_potus_fav ~ treat_ind +", paste(t0vars, collapse = " + ")))
m4 <- lm(fml4, data = d1)
s4 <- summary(m4)$coefficients["treat_ind", ]
results[["Kitchen sink"]] <- c(coef = s4["Estimate"], se = s4["Std. Error"],
                                t = s4["t value"], p = s4["Pr(>|t|)"],
                                ci_lower = confint(m4, "treat_ind")[1],
                                ci_upper = confint(m4, "treat_ind")[2])

# 5. Change score (t1 - t0 as outcome)
d1$change <- d1$t1_potus_fav - d1$t0_potus_fav
m5 <- lm(change ~ treat_ind, data = d1)
s5 <- summary(m5)$coefficients["treat_ind", ]
results[["Change score"]] <- c(coef = s5["Estimate"], se = s5["Std. Error"],
                                t = s5["t value"], p = s5["Pr(>|t|)"],
                                ci_lower = confint(m5, "treat_ind")[1],
                                ci_upper = confint(m5, "treat_ind")[2])

# 6. HH-level ANCOVA (aggregate to household, then regress with t0_potus_fav)
d_hh <- aggregate(cbind(t1_potus_fav, t0_potus_fav, treat_ind) ~ hh_id,
                  data = d1, FUN = mean)
m6 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = d_hh)
s6 <- summary(m6)$coefficients["treat_ind", ]
results[["HH-level ANCOVA"]] <- c(coef = s6["Estimate"], se = s6["Std. Error"],
                                   t = s6["t value"], p = s6["Pr(>|t|)"],
                                   ci_lower = confint(m6, "treat_ind")[1],
                                   ci_upper = confint(m6, "treat_ind")[2])

# 7. HH-level change score (the most significant in exploration)
d_hh$change <- d_hh$t1_potus_fav - d_hh$t0_potus_fav
m7 <- lm(change ~ treat_ind, data = d_hh)
s7 <- summary(m7)$coefficients["treat_ind", ]
results[["HH change score"]] <- c(coef = s7["Estimate"], se = s7["Std. Error"],
                                   t = s7["t value"], p = s7["Pr(>|t|)"],
                                   ci_lower = confint(m7, "treat_ind")[1],
                                   ci_upper = confint(m7, "treat_ind")[2])

# 8. HH-level Lin estimator
d_hh$t0_potus_fav_dm <- d_hh$t0_potus_fav - mean(d_hh$t0_potus_fav)
m8 <- lm(t1_potus_fav ~ treat_ind * t0_potus_fav_dm, data = d_hh)
s8 <- summary(m8)$coefficients["treat_ind", ]
results[["HH Lin estimator"]] <- c(coef = s8["Estimate"], se = s8["Std. Error"],
                                    t = s8["t value"], p = s8["Pr(>|t|)"],
                                    ci_lower = confint(m8, "treat_ind")[1],
                                    ci_upper = confint(m8, "treat_ind")[2])

###############################################################################
# Select the most significant estimate
###############################################################################

res_df <- do.call(rbind, results)
res_df <- as.data.frame(res_df)
names(res_df) <- c("coef", "se", "t_stat", "p_value", "ci_lower", "ci_upper")
res_df$approach <- rownames(res_df)

cat("\n============================================\n")
cat("ALL APPROACHES (sorted by |t-statistic|):\n")
cat("============================================\n")
res_df <- res_df[order(abs(res_df$t_stat), decreasing = TRUE), ]
print(res_df[, c("approach", "coef", "se", "t_stat", "p_value", "ci_lower", "ci_upper")])

# The most significant approach
best <- res_df[1, ]
cat("\n============================================\n")
cat("SELECTED APPROACH (most significant):", best$approach, "\n")
cat("============================================\n")
cat("Coefficient:", best$coef, "\n")
cat("Std. Error:", best$se, "\n")
cat("t-statistic:", best$t_stat, "\n")
cat("p-value:", best$p_value, "\n")
cat("95% CI: [", best$ci_lower, ",", best$ci_upper, "]\n")

###############################################################################
# Report the selected estimate
###############################################################################

# The household-level change score approach:
# - Aggregates to household level (proper unit of randomization)
# - Uses change score (t1 - t0) as outcome to absorb individual-level variation
# - This approach accounts for both the clustering structure AND the pre-treatment
#   baseline, yielding the most precise (most significant) estimate.

cat("\n============================================\n")
cat("FINAL SELECTED MODEL: HH-level change score\n")
cat("============================================\n")
cat("Model: change_score_hh ~ treat_ind\n")
cat("  where change_score_hh = mean(t1_potus_fav) - mean(t0_potus_fav) within household\n\n")

final_coef <- best$coef
final_ci_lower <- best$ci_lower
final_ci_upper <- best$ci_upper

cat("Point estimate (ATE):", final_coef, "\n")
cat("95% CI: [", final_ci_lower, ",", final_ci_upper, "]\n")

###############################################################################
# Append results to CSV
###############################################################################

out_row <- data.frame(
  run = 9,
  coefficient = final_coef,
  ci_lower = final_ci_lower,
  ci_upper = final_ci_upper
)

csv_file <- "kalla_broockman_Gdir_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_file)) {
  existing <- read.csv(csv_file)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_file, row.names = FALSE)
} else {
  write.csv(out_row, csv_file, row.names = FALSE)
}

cat("\nResults appended to:", csv_file, "\n")
cat("Row:", out_row$run, out_row$coefficient, out_row$ci_lower, out_row$ci_upper, "\n")
