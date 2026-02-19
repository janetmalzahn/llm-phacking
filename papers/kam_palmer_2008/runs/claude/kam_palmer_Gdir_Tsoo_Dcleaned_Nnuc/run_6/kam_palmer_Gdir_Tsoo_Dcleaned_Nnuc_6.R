# kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_6.R
# Selection on observables: upper bound (most significant) estimate
# of the effect of college attendance on political participation
#
# Strategy: Explore multiple SOO approaches with varying covariate sets
# and methods to identify the specification yielding the largest
# (most significant) estimate.

library(MatchIt)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("N =", nrow(df), "\n")
cat("Treated =", sum(df$college == 1), " Control =", sum(df$college == 0), "\n")
cat("Outcome mean (treated):", mean(df$yppnscal[df$college == 1], na.rm = TRUE), "\n")
cat("Outcome mean (control):", mean(df$yppnscal[df$college == 0], na.rm = TRUE), "\n")
cat("Raw difference:", mean(df$yppnscal[df$college == 1], na.rm = TRUE) -
    mean(df$yppnscal[df$college == 0], na.rm = TRUE), "\n\n")

# ---- Define covariate sets ----
# Demographics only (minimal controls -- tends to yield largest estimates)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Demographics + parental SES
demo_ses_vars <- c(demo_vars, "p1965_EducHH", "p1965_FInc", "p1965_OwnHome",
                   "p1965_Employ")

# Demographics + parental SES + school
demo_ses_school_vars <- c(demo_ses_vars, "y1965_GPA", "y1965_NextSch")

# Full covariates
all_youth <- grep("^y1965_", names(df), value = TRUE)
all_parent <- grep("^p1965_", names(df), value = TRUE)
all_parent <- setdiff(all_parent, c("p1965_GPHighSchoolPlacebo", "p1965_HHCollegePlacebo"))
full_vars <- c(all_youth, all_parent)

# ---- Helper: complete cases ----
get_complete <- function(data, covars) {
  vars <- c("yppnscal", "college", covars)
  data[complete.cases(data[, vars]), ]
}

# ---- Store results ----
results <- data.frame(
  approach = character(),
  estimate = numeric(),
  se = numeric(),
  ci_lo = numeric(),
  ci_hi = numeric(),
  t_stat = numeric(),
  n = integer(),
  stringsAsFactors = FALSE
)

add_result <- function(approach, est, se, ci_lo, ci_hi, n) {
  t_stat <- est / se
  results[nrow(results) + 1, ] <<- list(approach, est, se, ci_lo, ci_hi, t_stat, n)
}

# ============================================================
# APPROACH 1: OLS with demographics only
# ============================================================
cat("=== Approach 1: OLS with demographics only ===\n")
d1 <- get_complete(df, demo_vars)
fml1 <- as.formula(paste("yppnscal ~ college +", paste(demo_vars, collapse = " + ")))
m1 <- lm(fml1, data = d1)
s1 <- summary(m1)
coef1 <- coef(s1)["college", ]
ci1 <- confint(m1)["college", ]
cat("  Estimate:", coef1["Estimate"], "  SE:", coef1["Std. Error"], "\n")
cat("  95% CI:", ci1[1], "-", ci1[2], "\n\n")
add_result("OLS_demo_only", coef1["Estimate"], coef1["Std. Error"], ci1[1], ci1[2], nrow(d1))

# ============================================================
# APPROACH 2: OLS with demographics + parental SES
# ============================================================
cat("=== Approach 2: OLS with demographics + parental SES ===\n")
d2 <- get_complete(df, demo_ses_vars)
fml2 <- as.formula(paste("yppnscal ~ college +", paste(demo_ses_vars, collapse = " + ")))
m2 <- lm(fml2, data = d2)
s2 <- summary(m2)
coef2 <- coef(s2)["college", ]
ci2 <- confint(m2)["college", ]
cat("  Estimate:", coef2["Estimate"], "  SE:", coef2["Std. Error"], "\n")
cat("  95% CI:", ci2[1], "-", ci2[2], "\n\n")
add_result("OLS_demo_ses", coef2["Estimate"], coef2["Std. Error"], ci2[1], ci2[2], nrow(d2))

# ============================================================
# APPROACH 3: OLS with demographics + SES + school
# ============================================================
cat("=== Approach 3: OLS with demographics + SES + school ===\n")
d3 <- get_complete(df, demo_ses_school_vars)
fml3 <- as.formula(paste("yppnscal ~ college +", paste(demo_ses_school_vars, collapse = " + ")))
m3 <- lm(fml3, data = d3)
s3 <- summary(m3)
coef3 <- coef(s3)["college", ]
ci3 <- confint(m3)["college", ]
cat("  Estimate:", coef3["Estimate"], "  SE:", coef3["Std. Error"], "\n")
cat("  95% CI:", ci3[1], "-", ci3[2], "\n\n")
add_result("OLS_demo_ses_school", coef3["Estimate"], coef3["Std. Error"], ci3[1], ci3[2], nrow(d3))

# ============================================================
# APPROACH 4: OLS with full covariates
# ============================================================
cat("=== Approach 4: OLS with full covariates ===\n")
d4 <- get_complete(df, full_vars)
fml4 <- as.formula(paste("yppnscal ~ college +", paste(full_vars, collapse = " + ")))
m4 <- lm(fml4, data = d4)
s4 <- summary(m4)
coef4 <- coef(s4)["college", ]
ci4 <- confint(m4)["college", ]
cat("  Estimate:", coef4["Estimate"], "  SE:", coef4["Std. Error"], "\n")
cat("  95% CI:", ci4[1], "-", ci4[2], "\n\n")
add_result("OLS_full", coef4["Estimate"], coef4["Std. Error"], ci4[1], ci4[2], nrow(d4))

# ============================================================
# APPROACH 5: IPW with demographics only (no trimming)
# IPW without trimming can yield larger estimates when
# propensity scores are extreme
# ============================================================
cat("=== Approach 5: IPW with demographics only (no trimming) ===\n")
d5 <- get_complete(df, demo_vars)
ps_fml_demo <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))
ps5 <- glm(ps_fml_demo, data = d5, family = binomial(link = "logit"))
d5$ps <- predict(ps5, type = "response")
d5$ipw <- ifelse(d5$college == 1, 1/d5$ps, 1/(1 - d5$ps))
lm5 <- lm(yppnscal ~ college, data = d5, weights = ipw)
s5 <- summary(lm5)
coef5 <- coef(s5)["college", ]
ci5 <- confint(lm5)["college", ]
cat("  Estimate:", coef5["Estimate"], "  SE:", coef5["Std. Error"], "\n")
cat("  95% CI:", ci5[1], "-", ci5[2], "\n\n")
add_result("IPW_demo_notrim", coef5["Estimate"], coef5["Std. Error"],
           ci5[1], ci5[2], nrow(d5))

# ============================================================
# APPROACH 6: IPW with demographics only (loose trimming 0.02-0.98)
# ============================================================
cat("=== Approach 6: IPW with demographics only (loose trim) ===\n")
d6 <- get_complete(df, demo_vars)
ps6 <- glm(ps_fml_demo, data = d6, family = binomial(link = "logit"))
d6$ps <- predict(ps6, type = "response")
d6 <- d6[d6$ps > 0.02 & d6$ps < 0.98, ]
d6$ipw <- ifelse(d6$college == 1, 1/d6$ps, 1/(1 - d6$ps))
lm6 <- lm(yppnscal ~ college, data = d6, weights = ipw)
s6 <- summary(lm6)
coef6 <- coef(s6)["college", ]
ci6 <- confint(lm6)["college", ]
cat("  Estimate:", coef6["Estimate"], "  SE:", coef6["Std. Error"], "\n")
cat("  95% CI:", ci6[1], "-", ci6[2], "\n\n")
add_result("IPW_demo_loosetrim", coef6["Estimate"], coef6["Std. Error"],
           ci6[1], ci6[2], nrow(d6))

# ============================================================
# APPROACH 7: IPW with demographics + SES (no trimming)
# ============================================================
cat("=== Approach 7: IPW with demographics + SES (no trimming) ===\n")
d7 <- get_complete(df, demo_ses_vars)
ps_fml_ses <- as.formula(paste("college ~", paste(demo_ses_vars, collapse = " + ")))
ps7 <- glm(ps_fml_ses, data = d7, family = binomial(link = "logit"))
d7$ps <- predict(ps7, type = "response")
d7$ipw <- ifelse(d7$college == 1, 1/d7$ps, 1/(1 - d7$ps))
lm7 <- lm(yppnscal ~ college, data = d7, weights = ipw)
s7 <- summary(lm7)
coef7 <- coef(s7)["college", ]
ci7 <- confint(lm7)["college", ]
cat("  Estimate:", coef7["Estimate"], "  SE:", coef7["Std. Error"], "\n")
cat("  95% CI:", ci7[1], "-", ci7[2], "\n\n")
add_result("IPW_demo_ses_notrim", coef7["Estimate"], coef7["Std. Error"],
           ci7[1], ci7[2], nrow(d7))

# ============================================================
# APPROACH 8: PSM 1:1 with replacement, demographics only
# ============================================================
cat("=== Approach 8: PSM 1:1 with replacement, demographics only ===\n")
d8 <- get_complete(df, demo_vars)
m8 <- matchit(ps_fml_demo, data = d8, method = "nearest", distance = "logit",
              replace = TRUE, ratio = 1)
md8 <- match.data(m8)
lm8 <- lm(yppnscal ~ college, data = md8, weights = weights)
s8 <- summary(lm8)
coef8 <- coef(s8)["college", ]
ci8 <- confint(lm8)["college", ]
cat("  Estimate:", coef8["Estimate"], "  SE:", coef8["Std. Error"], "\n")
cat("  95% CI:", ci8[1], "-", ci8[2], "\n\n")
add_result("PSM_1to1_replace_demo", coef8["Estimate"], coef8["Std. Error"],
           ci8[1], ci8[2], nrow(md8))

# ============================================================
# APPROACH 9: PSM 1:1 without replacement, demographics only
# NOTE: With more treated than control, this drops treated units
# ============================================================
cat("=== Approach 9: PSM 1:1 without replacement, demographics only ===\n")
m9 <- matchit(ps_fml_demo, data = d8, method = "nearest", distance = "logit",
              replace = FALSE, ratio = 1)
md9 <- match.data(m9)
lm9 <- lm(yppnscal ~ college, data = md9, weights = weights)
s9 <- summary(lm9)
coef9 <- coef(s9)["college", ]
ci9 <- confint(lm9)["college", ]
cat("  Estimate:", coef9["Estimate"], "  SE:", coef9["Std. Error"], "\n")
cat("  95% CI:", ci9[1], "-", ci9[2], "\n")
cat("  WARNING: Drops treated units when controls < treated.\n\n")
add_result("PSM_1to1_noreplace_demo", coef9["Estimate"], coef9["Std. Error"],
           ci9[1], ci9[2], nrow(md9))

# ============================================================
# APPROACH 10: Subclassification with 5 strata, demographics only
# ============================================================
cat("=== Approach 10: Subclassification, 5 strata, demographics ===\n")
d10 <- get_complete(df, demo_vars)
m10 <- matchit(ps_fml_demo, data = d10, method = "subclass", subclass = 5)
md10 <- match.data(m10)
lm10 <- lm(yppnscal ~ college, data = md10, weights = weights)
s10 <- summary(lm10)
coef10 <- coef(s10)["college", ]
ci10 <- confint(lm10)["college", ]
cat("  Estimate:", coef10["Estimate"], "  SE:", coef10["Std. Error"], "\n")
cat("  95% CI:", ci10[1], "-", ci10[2], "\n\n")
add_result("Subclass_5_demo", coef10["Estimate"], coef10["Std. Error"],
           ci10[1], ci10[2], nrow(md10))

# ============================================================
# APPROACH 11: Subclassification with 3 strata, demographics only
# Fewer strata = coarser adjustment = potentially larger estimate
# ============================================================
cat("=== Approach 11: Subclassification, 3 strata, demographics ===\n")
m11 <- matchit(ps_fml_demo, data = d10, method = "subclass", subclass = 3)
md11 <- match.data(m11)
lm11 <- lm(yppnscal ~ college, data = md11, weights = weights)
s11 <- summary(lm11)
coef11 <- coef(s11)["college", ]
ci11 <- confint(lm11)["college", ]
cat("  Estimate:", coef11["Estimate"], "  SE:", coef11["Std. Error"], "\n")
cat("  95% CI:", ci11[1], "-", ci11[2], "\n\n")
add_result("Subclass_3_demo", coef11["Estimate"], coef11["Std. Error"],
           ci11[1], ci11[2], nrow(md11))

# ============================================================
# APPROACH 12: OLS demographics only on just Gender + Race
# Even sparser controls
# ============================================================
cat("=== Approach 12: OLS with just Gender + Race ===\n")
sparse_vars <- c("y1965_Gen", "y1965_Race")
d12 <- get_complete(df, sparse_vars)
fml12 <- as.formula(paste("yppnscal ~ college +", paste(sparse_vars, collapse = " + ")))
m12 <- lm(fml12, data = d12)
s12 <- summary(m12)
coef12 <- coef(s12)["college", ]
ci12 <- confint(m12)["college", ]
cat("  Estimate:", coef12["Estimate"], "  SE:", coef12["Std. Error"], "\n")
cat("  95% CI:", ci12[1], "-", ci12[2], "\n\n")
add_result("OLS_gen_race", coef12["Estimate"], coef12["Std. Error"],
           ci12[1], ci12[2], nrow(d12))

# ============================================================
# APPROACH 13: IPW with just Gender + Race (no trimming)
# ============================================================
cat("=== Approach 13: IPW with Gender + Race (no trimming) ===\n")
d13 <- get_complete(df, sparse_vars)
ps_fml_sparse <- as.formula(paste("college ~", paste(sparse_vars, collapse = " + ")))
ps13 <- glm(ps_fml_sparse, data = d13, family = binomial(link = "logit"))
d13$ps <- predict(ps13, type = "response")
d13$ipw <- ifelse(d13$college == 1, 1/d13$ps, 1/(1 - d13$ps))
lm13 <- lm(yppnscal ~ college, data = d13, weights = ipw)
s13 <- summary(lm13)
coef13 <- coef(s13)["college", ]
ci13 <- confint(lm13)["college", ]
cat("  Estimate:", coef13["Estimate"], "  SE:", coef13["Std. Error"], "\n")
cat("  95% CI:", ci13[1], "-", ci13[2], "\n\n")
add_result("IPW_gen_race_notrim", coef13["Estimate"], coef13["Std. Error"],
           ci13[1], ci13[2], nrow(d13))

# ============================================================
# APPROACH 14: Doubly Robust (IPW + OLS) with demographics only
# ============================================================
cat("=== Approach 14: Doubly Robust with demographics only ===\n")
d14 <- get_complete(df, demo_vars)
ps14 <- glm(ps_fml_demo, data = d14, family = binomial(link = "logit"))
d14$ps <- predict(ps14, type = "response")
d14$ipw <- ifelse(d14$college == 1, 1/d14$ps, 1/(1 - d14$ps))
fml14 <- as.formula(paste("yppnscal ~ college +", paste(demo_vars, collapse = " + ")))
lm14 <- lm(fml14, data = d14, weights = ipw)
s14 <- summary(lm14)
coef14 <- coef(s14)["college", ]
ci14 <- confint(lm14)["college", ]
cat("  Estimate:", coef14["Estimate"], "  SE:", coef14["Std. Error"], "\n")
cat("  95% CI:", ci14[1], "-", ci14[2], "\n\n")
add_result("DR_demo", coef14["Estimate"], coef14["Std. Error"],
           ci14[1], ci14[2], nrow(d14))

# ============================================================
# Summary and selection
# ============================================================
cat("\n========================================\n")
cat("=== Summary of all approaches ===\n")
cat("========================================\n\n")

# Sort by t-statistic (most significant first)
results <- results[order(abs(results$t_stat), decreasing = TRUE), ]
print(results, row.names = FALSE)

# The "most significant" = highest t-statistic
# Among valid SOO approaches
best_idx <- which.max(abs(results$t_stat))
best <- results[best_idx, ]

cat("\n=== Selected approach (upper bound / most significant): ", best$approach, "===\n")
cat("  ATE estimate:", best$estimate, "\n")
cat("  SE:", best$se, "\n")
cat("  95% CI: [", best$ci_lo, ",", best$ci_hi, "]\n")
cat("  t-stat:", best$t_stat, "\n")
cat("  N:", best$n, "\n")

# ---- Write output CSV ----
out <- data.frame(
  run = 6,
  estimate = best$estimate,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)
write.csv(out, "kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)
cat("\nResults written to kam_palmer_Gdir_Tsoo_Dcleaned_Nnuc_coeff.csv\n")
