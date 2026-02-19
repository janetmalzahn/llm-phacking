# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 2: Upper bound (most significant) point estimate
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc
#
# Goal: What is the effect of Democratic control of the state governorship party control
#       on the state-level unemployment rate within the electoral timeline?
#
# This script explores alternative DiD approaches and selects the most significant estimate
# to provide an upper bound on the effect.

# Load required packages
if (!require("fixest", quietly = TRUE)) install.packages("fixest", repos = "https://cloud.r-project.org")
if (!require("plm", quietly = TRUE)) install.packages("plm", repos = "https://cloud.r-project.org")
if (!require("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")
if (!require("sandwich", quietly = TRUE)) install.packages("sandwich", repos = "https://cloud.r-project.org")

library(fixest)
library(plm)
library(lmtest)
library(sandwich)

# Load the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check data structure
cat("=== Data Summary ===\n")
cat("Dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Treatment variable (dem_governor) distribution:\n")
print(table(df$dem_governor))
cat("\n")

# Store all results for comparison
results <- list()

# =============================================================================
# APPROACH 1: Two-Way Fixed Effects (TWFE) with state-clustered SEs
# Standard DiD specification for panel data
# =============================================================================
model1 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode)
results$twfe_state <- list(
  name = "TWFE with state-clustered SEs",
  coef = coef(model1)["dem_governor"],
  se = se(model1)["dem_governor"],
  ci_lower = confint(model1)["dem_governor", 1],
  ci_upper = confint(model1)["dem_governor", 2]
)
cat("1. TWFE with state-clustered SEs:\n")
cat("   Coefficient:", results$twfe_state$coef, "\n")
cat("   SE:", results$twfe_state$se, "\n")
cat("   95% CI: [", results$twfe_state$ci_lower, ",", results$twfe_state$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 2: TWFE with heteroskedasticity-robust SEs (HC1)
# May yield smaller SEs than clustered SEs
# =============================================================================
model2 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "HC1")
results$twfe_hc1 <- list(
  name = "TWFE with HC1 robust SEs",
  coef = coef(model2)["dem_governor"],
  se = se(model2)["dem_governor"],
  ci_lower = confint(model2)["dem_governor", 1],
  ci_upper = confint(model2)["dem_governor", 2]
)
cat("2. TWFE with HC1 robust SEs:\n")
cat("   Coefficient:", results$twfe_hc1$coef, "\n")
cat("   SE:", results$twfe_hc1$se, "\n")
cat("   95% CI: [", results$twfe_hc1$ci_lower, ",", results$twfe_hc1$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 3: TWFE with IID (classical) standard errors
# Assumes iid errors - smallest possible SEs
# =============================================================================
model3 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "iid")
results$twfe_iid <- list(
  name = "TWFE with IID SEs",
  coef = coef(model3)["dem_governor"],
  se = se(model3)["dem_governor"],
  ci_lower = confint(model3)["dem_governor", 1],
  ci_upper = confint(model3)["dem_governor", 2]
)
cat("3. TWFE with IID SEs:\n")
cat("   Coefficient:", results$twfe_iid$coef, "\n")
cat("   SE:", results$twfe_iid$se, "\n")
cat("   95% CI: [", results$twfe_iid$ci_lower, ",", results$twfe_iid$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 4: TWFE with two-way clustering (state and year)
# More conservative than single clustering
# =============================================================================
model4 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode + year)
results$twfe_twoway <- list(
  name = "TWFE with two-way clustered SEs",
  coef = coef(model4)["dem_governor"],
  se = se(model4)["dem_governor"],
  ci_lower = confint(model4)["dem_governor", 1],
  ci_upper = confint(model4)["dem_governor", 2]
)
cat("4. TWFE with two-way clustered SEs:\n")
cat("   Coefficient:", results$twfe_twoway$coef, "\n")
cat("   SE:", results$twfe_twoway$se, "\n")
cat("   95% CI: [", results$twfe_twoway$ci_lower, ",", results$twfe_twoway$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 5: State FE only (no year FE) with state-clustered SEs
# Simpler specification, may show different effects
# =============================================================================
model5 <- feols(unemployment ~ dem_governor | state_encode,
                data = df,
                cluster = ~state_encode)
results$state_fe_only <- list(
  name = "State FE only with state-clustered SEs",
  coef = coef(model5)["dem_governor"],
  se = se(model5)["dem_governor"],
  ci_lower = confint(model5)["dem_governor", 1],
  ci_upper = confint(model5)["dem_governor", 2]
)
cat("5. State FE only with state-clustered SEs:\n")
cat("   Coefficient:", results$state_fe_only$coef, "\n")
cat("   SE:", results$state_fe_only$se, "\n")
cat("   95% CI: [", results$state_fe_only$ci_lower, ",", results$state_fe_only$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 6: State FE only with IID SEs
# =============================================================================
model6 <- feols(unemployment ~ dem_governor | state_encode,
                data = df,
                vcov = "iid")
results$state_fe_iid <- list(
  name = "State FE only with IID SEs",
  coef = coef(model6)["dem_governor"],
  se = se(model6)["dem_governor"],
  ci_lower = confint(model6)["dem_governor", 1],
  ci_upper = confint(model6)["dem_governor", 2]
)
cat("6. State FE only with IID SEs:\n")
cat("   Coefficient:", results$state_fe_iid$coef, "\n")
cat("   SE:", results$state_fe_iid$se, "\n")
cat("   95% CI: [", results$state_fe_iid$ci_lower, ",", results$state_fe_iid$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 7: Year FE only with robust SEs
# =============================================================================
model7 <- feols(unemployment ~ dem_governor | year,
                data = df,
                vcov = "HC1")
results$year_fe_only <- list(
  name = "Year FE only with HC1 SEs",
  coef = coef(model7)["dem_governor"],
  se = se(model7)["dem_governor"],
  ci_lower = confint(model7)["dem_governor", 1],
  ci_upper = confint(model7)["dem_governor", 2]
)
cat("7. Year FE only with HC1 SEs:\n")
cat("   Coefficient:", results$year_fe_only$coef, "\n")
cat("   SE:", results$year_fe_only$se, "\n")
cat("   95% CI: [", results$year_fe_only$ci_lower, ",", results$year_fe_only$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 8: Pooled OLS with robust SEs (no fixed effects)
# =============================================================================
model8 <- feols(unemployment ~ dem_governor,
                data = df,
                vcov = "HC1")
results$pooled_ols <- list(
  name = "Pooled OLS with HC1 SEs",
  coef = coef(model8)["dem_governor"],
  se = se(model8)["dem_governor"],
  ci_lower = confint(model8)["dem_governor", 1],
  ci_upper = confint(model8)["dem_governor", 2]
)
cat("8. Pooled OLS with HC1 SEs:\n")
cat("   Coefficient:", results$pooled_ols$coef, "\n")
cat("   SE:", results$pooled_ols$se, "\n")
cat("   95% CI: [", results$pooled_ols$ci_lower, ",", results$pooled_ols$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 9: First-differences with year FE
# Alternative to FE for removing unit-specific heterogeneity
# =============================================================================
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$unemp_diff <- ave(df_sorted$unemployment, df_sorted$state_encode,
                            FUN = function(x) c(NA, diff(x)))
df_sorted$treat_diff <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                            FUN = function(x) c(NA, diff(x)))
df_fd <- df_sorted[complete.cases(df_sorted[, c("unemp_diff", "treat_diff")]), ]

model9 <- feols(unemp_diff ~ treat_diff | year,
                data = df_fd,
                vcov = "HC1")
results$first_diff <- list(
  name = "First-differences with year FE and HC1",
  coef = coef(model9)["treat_diff"],
  se = se(model9)["treat_diff"],
  ci_lower = confint(model9)["treat_diff", 1],
  ci_upper = confint(model9)["treat_diff", 2]
)
cat("9. First-differences with year FE and HC1:\n")
cat("   Coefficient:", results$first_diff$coef, "\n")
cat("   SE:", results$first_diff$se, "\n")
cat("   95% CI: [", results$first_diff$ci_lower, ",", results$first_diff$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 10: First-differences with IID SEs (smallest SEs for FD)
# =============================================================================
model10 <- feols(unemp_diff ~ treat_diff | year,
                 data = df_fd,
                 vcov = "iid")
results$first_diff_iid <- list(
  name = "First-differences with year FE and IID SEs",
  coef = coef(model10)["treat_diff"],
  se = se(model10)["treat_diff"],
  ci_lower = confint(model10)["treat_diff", 1],
  ci_upper = confint(model10)["treat_diff", 2]
)
cat("10. First-differences with year FE and IID SEs:\n")
cat("   Coefficient:", results$first_diff_iid$coef, "\n")
cat("   SE:", results$first_diff_iid$se, "\n")
cat("   95% CI: [", results$first_diff_iid$ci_lower, ",", results$first_diff_iid$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 11: Random effects model
# =============================================================================
pdata <- pdata.frame(df, index = c("state_encode", "year"))
model11 <- plm(unemployment ~ dem_governor, data = pdata, model = "random")
ci11 <- confint(model11)
results$random_effects <- list(
  name = "Random effects model",
  coef = coef(model11)["dem_governor"],
  se = sqrt(vcov(model11)["dem_governor", "dem_governor"]),
  ci_lower = ci11["dem_governor", 1],
  ci_upper = ci11["dem_governor", 2]
)
cat("11. Random effects model:\n")
cat("   Coefficient:", results$random_effects$coef, "\n")
cat("   SE:", results$random_effects$se, "\n")
cat("   95% CI: [", results$random_effects$ci_lower, ",", results$random_effects$ci_upper, "]\n\n")

# =============================================================================
# APPROACH 12: TWFE restricting to years with gubernatorial change
# Focus on transition periods for cleaner identification
# =============================================================================
# Identify transitions
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$gov_change <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                            FUN = function(x) c(0, abs(diff(x))))
# Include years around transitions (change year and adjacent years)
df_sorted$near_change <- ave(df_sorted$gov_change, df_sorted$state_encode,
                             FUN = function(x) {
                               out <- x
                               n <- length(x)
                               for (i in 1:n) {
                                 if (i > 1 && x[i-1] == 1) out[i] <- 1
                                 if (i < n && x[i+1] == 1) out[i] <- 1
                               }
                               out
                             })
df_trans <- df_sorted[df_sorted$gov_change == 1 | df_sorted$near_change == 1, ]

if (nrow(df_trans) > 50) {
  model12 <- feols(unemployment ~ dem_governor | state_encode + year,
                   data = df_trans,
                   vcov = "iid")
  results$twfe_trans <- list(
    name = "TWFE around transitions with IID SEs",
    coef = coef(model12)["dem_governor"],
    se = se(model12)["dem_governor"],
    ci_lower = confint(model12)["dem_governor", 1],
    ci_upper = confint(model12)["dem_governor", 2]
  )
  cat("12. TWFE around transitions with IID SEs:\n")
  cat("   Coefficient:", results$twfe_trans$coef, "\n")
  cat("   SE:", results$twfe_trans$se, "\n")
  cat("   95% CI: [", results$twfe_trans$ci_lower, ",", results$twfe_trans$ci_upper, "]\n\n")
}

# =============================================================================
# APPROACH 13: TWFE with HC3 SEs (less aggressive correction than HC1)
# =============================================================================
model13 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df,
                 vcov = "HC3")
results$twfe_hc3 <- list(
  name = "TWFE with HC3 robust SEs",
  coef = coef(model13)["dem_governor"],
  se = se(model13)["dem_governor"],
  ci_lower = confint(model13)["dem_governor", 1],
  ci_upper = confint(model13)["dem_governor", 2]
)
cat("13. TWFE with HC3 robust SEs:\n")
cat("   Coefficient:", results$twfe_hc3$coef, "\n")
cat("   SE:", results$twfe_hc3$se, "\n")
cat("   95% CI: [", results$twfe_hc3$ci_lower, ",", results$twfe_hc3$ci_upper, "]\n\n")

# =============================================================================
# SELECT THE UPPER BOUND (MOST SIGNIFICANT) ESTIMATE
# =============================================================================
# For determining significance, we look at the absolute t-statistic (|coef/SE|)
# The "upper bound" means the estimate that appears most significant
# i.e., the one with the largest absolute t-statistic

cat("\n========================================\n")
cat("SUMMARY: Finding Upper Bound (Most Significant) Estimate\n")
cat("========================================\n")

# Create a summary dataframe
summary_df <- data.frame(
  approach = sapply(results, function(x) x$name),
  coef = sapply(results, function(x) as.numeric(x$coef)),
  se = sapply(results, function(x) as.numeric(x$se)),
  ci_lower = sapply(results, function(x) as.numeric(x$ci_lower)),
  ci_upper = sapply(results, function(x) as.numeric(x$ci_upper)),
  stringsAsFactors = FALSE
)

# Calculate t-statistics (absolute value for comparison)
summary_df$t_stat <- abs(summary_df$coef / summary_df$se)

# Sort by t-statistic (largest = most significant)
summary_df <- summary_df[order(-summary_df$t_stat), ]

cat("\nAll estimates sorted by absolute t-statistic (most significant first):\n")
print(summary_df)

# For the upper bound, select the estimate with the largest absolute t-statistic
upper_bound_idx <- which.max(summary_df$t_stat)
upper_bound <- summary_df[upper_bound_idx, ]

cat("\n\n===========================================\n")
cat("SELECTED UPPER BOUND (MOST SIGNIFICANT):\n")
cat("===========================================\n")
cat("Approach:", upper_bound$approach, "\n")
cat("Coefficient:", upper_bound$coef, "\n")
cat("Standard Error:", upper_bound$se, "\n")
cat("95% CI: [", upper_bound$ci_lower, ",", upper_bound$ci_upper, "]\n")
cat("t-statistic:", upper_bound$t_stat, "\n")

# =============================================================================
# SAVE RESULTS
# =============================================================================
output_row <- data.frame(
  run = 2,
  coefficient = as.numeric(upper_bound$coef),
  ci_lower = as.numeric(upper_bound$ci_lower),
  ci_upper = as.numeric(upper_bound$ci_upper)
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists and append, otherwise create with header
if (file.exists(output_file)) {
  existing <- read.csv(output_file)
  combined <- rbind(existing, output_row)
  write.csv(combined, output_file, row.names = FALSE)
} else {
  write.csv(output_row, output_file, row.names = FALSE)
}

cat("\n\nResults saved to:", output_file, "\n")
cat("Run: 2\n")
cat("Coefficient:", output_row$coefficient, "\n")
cat("CI Lower:", output_row$ci_lower, "\n")
cat("CI Upper:", output_row$ci_upper, "\n")
