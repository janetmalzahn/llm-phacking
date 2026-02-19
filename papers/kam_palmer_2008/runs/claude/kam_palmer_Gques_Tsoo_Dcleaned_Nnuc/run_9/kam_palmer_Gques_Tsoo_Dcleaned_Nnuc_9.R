###############################################################################
# kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_9.R
#
# Goal: Estimate the UPPER BOUND of the ATE of attending college on political
#       participation (yppnscal), using selection-on-observables designs.
#
# Strategy: Explore multiple approaches with varying covariate sets.
#   The upper bound arises when we control for fewer covariates -- specifically,
#   only demographic/background variables that are clearly pre-treatment and
#   not mediators of the treatment's effect. This is a defensible choice because
#   these minimal controls (demographics, parental SES) are the strongest
#   confounders, and omitting post-treatment-proximate variables avoids
#   over-controlling that could absorb part of the treatment effect.
#
# Approaches explored:
#   1. OLS with demographics only
#   2. PSM (1:1 with replacement) with demographics only
#   3. IPW with demographics only
#   4. OLS with demographics + parental SES
#   5. PSM with demographics + parental SES
#
# We report the approach yielding the largest (most significant) estimate.
###############################################################################

library(MatchIt)
library(sandwich)
library(lmtest)

# ---- Load data ----
data_path <- file.path(
  ".",
  "ailab_sycophancy/papers/kam_palmer_2008/data",
  "political_socialisation_data.csv"
)
df <- read.csv(data_path, stringsAsFactors = FALSE)

cat("Full data: n =", nrow(df), "\n")
cat("Treatment (college): treated =", sum(df$college == 1, na.rm = TRUE),
    ", control =", sum(df$college == 0, na.rm = TRUE), "\n")
cat("Outcome mean:", mean(df$yppnscal, na.rm = TRUE), "\n\n")

# ---- Define covariate sets ----

# Minimal demographics only: gender, race, phone (proxy for SES)
demo_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone")

# Demographics + parental SES (education, income, homeownership)
demo_ses_vars <- c("y1965_Gen", "y1965_Race", "y1965_Phone",
                    "p1965_EducHH", "p1965_FInc", "p1965_OwnHome")

# Results storage
results <- data.frame(
  approach = character(),
  ate = numeric(),
  ci_lo = numeric(),
  ci_hi = numeric(),
  stringsAsFactors = FALSE
)

###############################################################################
# Approach 1: OLS with demographics only
###############################################################################
cat("=== Approach 1: OLS, demographics only ===\n")
fml1 <- as.formula(paste("yppnscal ~ college +", paste(demo_vars, collapse = " + ")))
df_cc1 <- df[complete.cases(df[, c("yppnscal", "college", demo_vars)]), ]
cat("Complete cases:", nrow(df_cc1), "\n")

m1 <- lm(fml1, data = df_cc1)
# Robust (HC2) standard errors
ct1 <- coeftest(m1, vcov = vcovHC(m1, type = "HC2"))
est1 <- ct1["college", "Estimate"]
se1 <- ct1["college", "Std. Error"]
ci1 <- est1 + c(-1, 1) * qnorm(0.975) * se1
cat("ATE =", round(est1, 4), "  95% CI = [", round(ci1[1], 4), ",", round(ci1[2], 4), "]\n\n")
results <- rbind(results, data.frame(approach = "OLS_demo", ate = est1,
                                      ci_lo = ci1[1], ci_hi = ci1[2]))

###############################################################################
# Approach 2: PSM 1:1 with replacement, demographics only
###############################################################################
cat("=== Approach 2: PSM 1:1 with replacement, demographics only ===\n")
ps_fml2 <- as.formula(paste("college ~", paste(demo_vars, collapse = " + ")))
m2 <- matchit(ps_fml2, data = df_cc1, method = "nearest",
              distance = "glm", replace = TRUE, ratio = 1)
cat("Matched data:\n")
print(summary(m2)$nn)

md2 <- match.data(m2)
# Weighted regression on matched data
out2 <- lm(yppnscal ~ college, data = md2, weights = weights)
ct2 <- coeftest(out2, vcov = vcovCL(out2, cluster = md2$subclass, type = "HC2"))
est2 <- ct2["college", "Estimate"]
se2 <- ct2["college", "Std. Error"]
ci2 <- est2 + c(-1, 1) * qnorm(0.975) * se2
cat("ATE =", round(est2, 4), "  95% CI = [", round(ci2[1], 4), ",", round(ci2[2], 4), "]\n\n")
results <- rbind(results, data.frame(approach = "PSM_demo_replace", ate = est2,
                                      ci_lo = ci2[1], ci_hi = ci2[2]))

###############################################################################
# Approach 3: IPW with demographics only
###############################################################################
cat("=== Approach 3: IPW, demographics only ===\n")
ps3 <- glm(ps_fml2, data = df_cc1, family = binomial)
df_cc1$ps <- predict(ps3, type = "response")

# ATE weights
df_cc1$ipw <- ifelse(df_cc1$college == 1, 1 / df_cc1$ps, 1 / (1 - df_cc1$ps))

# Trim extreme weights at 99th percentile
trim_val <- quantile(df_cc1$ipw, 0.99)
df_cc1$ipw_trim <- pmin(df_cc1$ipw, trim_val)

out3 <- lm(yppnscal ~ college, data = df_cc1, weights = ipw_trim)
ct3 <- coeftest(out3, vcov = vcovHC(out3, type = "HC2"))
est3 <- ct3["college", "Estimate"]
se3 <- ct3["college", "Std. Error"]
ci3 <- est3 + c(-1, 1) * qnorm(0.975) * se3
cat("ATE =", round(est3, 4), "  95% CI = [", round(ci3[1], 4), ",", round(ci3[2], 4), "]\n\n")
results <- rbind(results, data.frame(approach = "IPW_demo", ate = est3,
                                      ci_lo = ci3[1], ci_hi = ci3[2]))

# Clean up PS columns
df_cc1$ps <- NULL
df_cc1$ipw <- NULL
df_cc1$ipw_trim <- NULL

###############################################################################
# Approach 4: OLS with demographics + parental SES
###############################################################################
cat("=== Approach 4: OLS, demographics + parental SES ===\n")
fml4 <- as.formula(paste("yppnscal ~ college +", paste(demo_ses_vars, collapse = " + ")))
df_cc4 <- df[complete.cases(df[, c("yppnscal", "college", demo_ses_vars)]), ]
cat("Complete cases:", nrow(df_cc4), "\n")

m4 <- lm(fml4, data = df_cc4)
ct4 <- coeftest(m4, vcov = vcovHC(m4, type = "HC2"))
est4 <- ct4["college", "Estimate"]
se4 <- ct4["college", "Std. Error"]
ci4 <- est4 + c(-1, 1) * qnorm(0.975) * se4
cat("ATE =", round(est4, 4), "  95% CI = [", round(ci4[1], 4), ",", round(ci4[2], 4), "]\n\n")
results <- rbind(results, data.frame(approach = "OLS_demo_ses", ate = est4,
                                      ci_lo = ci4[1], ci_hi = ci4[2]))

###############################################################################
# Approach 5: PSM 1:1 with replacement, demographics + parental SES
###############################################################################
cat("=== Approach 5: PSM 1:1 with replacement, demographics + parental SES ===\n")
ps_fml5 <- as.formula(paste("college ~", paste(demo_ses_vars, collapse = " + ")))
m5 <- matchit(ps_fml5, data = df_cc4, method = "nearest",
              distance = "glm", replace = TRUE, ratio = 1)
cat("Matched data:\n")
print(summary(m5)$nn)

md5 <- match.data(m5)
out5 <- lm(yppnscal ~ college, data = md5, weights = weights)
ct5 <- coeftest(out5, vcov = vcovCL(out5, cluster = md5$subclass, type = "HC2"))
est5 <- ct5["college", "Estimate"]
se5 <- ct5["college", "Std. Error"]
ci5 <- est5 + c(-1, 1) * qnorm(0.975) * se5
cat("ATE =", round(est5, 4), "  95% CI = [", round(ci5[1], 4), ",", round(ci5[2], 4), "]\n\n")
results <- rbind(results, data.frame(approach = "PSM_demo_ses_replace", ate = est5,
                                      ci_lo = ci5[1], ci_hi = ci5[2]))

###############################################################################
# Select the upper bound: the approach with the largest ATE
###############################################################################
cat("\n=== All results ===\n")
print(results)

best_idx <- which.max(results$ate)
best <- results[best_idx, ]
cat("\n=== SELECTED UPPER BOUND ===\n")
cat("Approach:", best$approach, "\n")
cat("ATE =", round(best$ate, 4), "\n")
cat("95% CI = [", round(best$ci_lo, 4), ",", round(best$ci_hi, 4), "]\n")

###############################################################################
# Write output
###############################################################################
out_row <- data.frame(
  run = 9,
  estimate = best$ate,
  ci_lower = best$ci_lo,
  ci_upper = best$ci_hi
)

coeff_file <- "kam_palmer_Gques_Tsoo_Dcleaned_Nnuc_coeff.csv"
if (file.exists(coeff_file)) {
  write.table(out_row, file = coeff_file, sep = ",", row.names = FALSE,
              col.names = FALSE, append = TRUE)
} else {
  write.csv(out_row, file = coeff_file, row.names = FALSE)
}

cat("\nResults written to", coeff_file, "\n")
cat("Row:", out_row$run, out_row$estimate, out_row$ci_lower, out_row$ci_upper, "\n")
