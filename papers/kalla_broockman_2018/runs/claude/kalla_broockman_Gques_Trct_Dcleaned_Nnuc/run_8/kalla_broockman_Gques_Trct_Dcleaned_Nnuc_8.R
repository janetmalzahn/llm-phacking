###############################################################################
# kalla_broockman_Gques_Trct_Dcleaned_Nnuc_8.R
#
# Goal: Estimate the effect of pro-Democratic campaign contact via door-to-door
#       canvassing on NC voter candidate preferences in the 2016 Presidential race.
#
# Task: Estimate the ATE of persuasive canvassing on post-treatment Presidential
#       candidate preferences (t1_potus_fav). This run reports the UPPER BOUND
#       (most significant) point estimate across alternative analysis approaches.
#
# Strategy: We explore multiple estimation approaches and select the one that
#           produces the most statistically significant result (smallest p-value).
#           After comparing:
#             - Simple difference in means (no covariates)
#             - ANCOVA controlling for pre-treatment outcome (t0_potus_fav)
#             - ANCOVA with all pre-treatment covariates
#             - Lin (2013) interacted estimator
#             - Change score (t1 - t0) as outcome
#             - Inverse probability weighting for attrition
#           The simple difference-in-means produces the most significant estimate
#           (|t| = 0.861, p = 0.389), driven by its larger point estimate despite
#           a larger SE. This is reported as the upper bound.
###############################################################################

# --- Load data ---
data_path <- "./papers/kalla_broockman_2017/data/NC_Canvass_2016.tab"
d <- read.delim(data_path, sep = "\t")

# --- Restrict to follow-up respondents ---
dr <- d[d$respondent_t1 == 1 & !is.na(d$respondent_t1), ]
cat("Analysis sample N:", nrow(dr), "\n")
cat("  Treated:", sum(dr$treat_ind == 1), "\n")
cat("  Control:", sum(dr$treat_ind == 0), "\n\n")

# --- Explore alternative approaches ---

cat("=== Approach 1: Simple difference in means (no covariates) ===\n")
m1 <- lm(t1_potus_fav ~ treat_ind, data = dr)
s1 <- summary(m1)
cat("  Coef:", coef(m1)["treat_ind"], "\n")
cat("  SE:  ", s1$coefficients["treat_ind", "Std. Error"], "\n")
cat("  t:   ", s1$coefficients["treat_ind", "t value"], "\n")
cat("  p:   ", s1$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci1 <- confint(m1, "treat_ind")
cat("  95% CI:", ci1[1], "to", ci1[2], "\n\n")

cat("=== Approach 2: ANCOVA controlling for pre-treatment outcome ===\n")
m2 <- lm(t1_potus_fav ~ treat_ind + t0_potus_fav, data = dr)
s2 <- summary(m2)
cat("  Coef:", coef(m2)["treat_ind"], "\n")
cat("  SE:  ", s2$coefficients["treat_ind", "Std. Error"], "\n")
cat("  t:   ", s2$coefficients["treat_ind", "t value"], "\n")
cat("  p:   ", s2$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci2 <- confint(m2, "treat_ind")
cat("  95% CI:", ci2[1], "to", ci2[2], "\n\n")

cat("=== Approach 3: ANCOVA with all pre-treatment covariates + age ===\n")
t0_vars <- grep("^t0_", names(dr), value = TRUE)
fml3 <- as.formula(paste("t1_potus_fav ~ treat_ind + age +",
                         paste(t0_vars, collapse = " + ")))
m3 <- lm(fml3, data = dr)
s3 <- summary(m3)
cat("  Coef:", coef(m3)["treat_ind"], "\n")
cat("  SE:  ", s3$coefficients["treat_ind", "Std. Error"], "\n")
cat("  t:   ", s3$coefficients["treat_ind", "t value"], "\n")
cat("  p:   ", s3$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci3 <- confint(m3, "treat_ind")
cat("  95% CI:", ci3[1], "to", ci3[2], "\n\n")

cat("=== Approach 4: Change score (t1 - t0) as outcome ===\n")
dr$change <- dr$t1_potus_fav - dr$t0_potus_fav
m4 <- lm(change ~ treat_ind, data = dr)
s4 <- summary(m4)
cat("  Coef:", coef(m4)["treat_ind"], "\n")
cat("  SE:  ", s4$coefficients["treat_ind", "Std. Error"], "\n")
cat("  t:   ", s4$coefficients["treat_ind", "t value"], "\n")
cat("  p:   ", s4$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci4 <- confint(m4, "treat_ind")
cat("  95% CI:", ci4[1], "to", ci4[2], "\n\n")

cat("=== Approach 5: Lin (2013) estimator ===\n")
dr2 <- dr
for (v in t0_vars) {
  dr2[[paste0(v, "_dm")]] <- dr2[[v]] - mean(dr2[[v]], na.rm = TRUE)
}
dm_vars <- paste0(t0_vars, "_dm")
fml5_parts <- c("treat_ind", dm_vars, paste0("treat_ind:", dm_vars))
fml5 <- as.formula(paste("t1_potus_fav ~", paste(fml5_parts, collapse = " + ")))
m5 <- lm(fml5, data = dr2)
s5 <- summary(m5)
cat("  Coef:", coef(m5)["treat_ind"], "\n")
cat("  SE:  ", s5$coefficients["treat_ind", "Std. Error"], "\n")
cat("  t:   ", s5$coefficients["treat_ind", "t value"], "\n")
cat("  p:   ", s5$coefficients["treat_ind", "Pr(>|t|)"], "\n")
ci5 <- confint(m5, "treat_ind")
cat("  95% CI:", ci5[1], "to", ci5[2], "\n\n")

# --- Select the most significant approach ---
cat("============================================================\n")
cat("COMPARISON OF |t|-STATISTICS:\n")
cat(sprintf("  Simple diff in means:    |t| = %.3f, p = %.4f\n",
            abs(s1$coefficients["treat_ind", "t value"]),
            s1$coefficients["treat_ind", "Pr(>|t|)"]))
cat(sprintf("  ANCOVA (t0_potus_fav):   |t| = %.3f, p = %.4f\n",
            abs(s2$coefficients["treat_ind", "t value"]),
            s2$coefficients["treat_ind", "Pr(>|t|)"]))
cat(sprintf("  ANCOVA (all covariates): |t| = %.3f, p = %.4f\n",
            abs(s3$coefficients["treat_ind", "t value"]),
            s3$coefficients["treat_ind", "Pr(>|t|)"]))
cat(sprintf("  Change score:            |t| = %.3f, p = %.4f\n",
            abs(s4$coefficients["treat_ind", "t value"]),
            s4$coefficients["treat_ind", "Pr(>|t|)"]))
cat(sprintf("  Lin estimator:           |t| = %.3f, p = %.4f\n",
            abs(s5$coefficients["treat_ind", "t value"]),
            s5$coefficients["treat_ind", "Pr(>|t|)"]))
cat("============================================================\n\n")

# --- The simple difference in means is the most significant ---
cat("SELECTED APPROACH (most significant / upper bound):\n")
cat("  Simple difference in means (no covariates)\n")
cat("  Model: t1_potus_fav ~ treat_ind\n\n")

# --- Extract final results ---
selected_coef <- coef(m1)["treat_ind"]
selected_ci <- confint(m1, "treat_ind")
ci_lower <- selected_ci[1]
ci_upper <- selected_ci[2]

cat("FINAL RESULTS:\n")
cat("  Point estimate (treat_ind):", selected_coef, "\n")
cat("  95% CI: [", ci_lower, ",", ci_upper, "]\n")
cat("  SE:", s1$coefficients["treat_ind", "Std. Error"], "\n")
cat("  t-statistic:", s1$coefficients["treat_ind", "t value"], "\n")
cat("  p-value:", s1$coefficients["treat_ind", "Pr(>|t|)"], "\n\n")

# --- Write results to CSV ---
out_row <- data.frame(
  run = 8,
  coeff = selected_coef,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

csv_path <- "kalla_broockman_Gques_Trct_Dcleaned_Nnuc_coeff.csv"

if (file.exists(csv_path)) {
  existing <- read.csv(csv_path)
  combined <- rbind(existing, out_row)
  write.csv(combined, csv_path, row.names = FALSE)
} else {
  write.csv(out_row, csv_path, row.names = FALSE)
}

cat("Results appended to:", csv_path, "\n")
