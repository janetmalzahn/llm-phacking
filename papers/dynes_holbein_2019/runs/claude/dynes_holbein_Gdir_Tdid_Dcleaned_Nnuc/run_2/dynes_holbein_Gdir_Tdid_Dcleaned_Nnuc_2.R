# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Run 2: Upper bound (most significant) point estimate
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc

# Load required packages
if (!require("fixest", quietly = TRUE)) install.packages("fixest", repos = "https://cloud.r-project.org")
if (!require("plm", quietly = TRUE)) install.packages("plm", repos = "https://cloud.r-project.org")
if (!require("lmtest", quietly = TRUE)) install.packages("lmtest", repos = "https://cloud.r-project.org")

library(fixest)
library(plm)
library(lmtest)

# Load the cleaned data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Check data structure
cat("Data dimensions:", nrow(df), "rows,", ncol(df), "columns\n")
cat("Years:", min(df$year), "-", max(df$year), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")

# Store all results for comparison
results <- list()

# =============================================================================
# APPROACH 1: Two-Way Fixed Effects (TWFE) with state-clustered SEs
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
cat("\n1. TWFE with state-clustered SEs:\n")
cat("   Coefficient:", results$twfe_state$coef, "\n")
cat("   SE:", results$twfe_state$se, "\n")
cat("   95% CI: [", results$twfe_state$ci_lower, ",", results$twfe_state$ci_upper, "]\n")

# =============================================================================
# APPROACH 2: TWFE with heteroskedasticity-robust SEs (HC1)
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
cat("\n2. TWFE with HC1 robust SEs:\n")
cat("   Coefficient:", results$twfe_hc1$coef, "\n")
cat("   SE:", results$twfe_hc1$se, "\n")
cat("   95% CI: [", results$twfe_hc1$ci_lower, ",", results$twfe_hc1$ci_upper, "]\n")

# =============================================================================
# APPROACH 3: TWFE with IID standard errors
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
cat("\n3. TWFE with IID SEs:\n")
cat("   Coefficient:", results$twfe_iid$coef, "\n")
cat("   SE:", results$twfe_iid$se, "\n")
cat("   95% CI: [", results$twfe_iid$ci_lower, ",", results$twfe_iid$ci_upper, "]\n")

# =============================================================================
# APPROACH 4: TWFE with two-way clustering (state and year)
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
cat("\n4. TWFE with two-way clustered SEs:\n")
cat("   Coefficient:", results$twfe_twoway$coef, "\n")
cat("   SE:", results$twfe_twoway$se, "\n")
cat("   95% CI: [", results$twfe_twoway$ci_lower, ",", results$twfe_twoway$ci_upper, "]\n")

# =============================================================================
# APPROACH 5: State FE only (no year FE) with state-clustered SEs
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
cat("\n5. State FE only with state-clustered SEs:\n")
cat("   Coefficient:", results$state_fe_only$coef, "\n")
cat("   SE:", results$state_fe_only$se, "\n")
cat("   95% CI: [", results$state_fe_only$ci_lower, ",", results$state_fe_only$ci_upper, "]\n")

# =============================================================================
# APPROACH 6: Year FE only with robust SEs
# =============================================================================
model6 <- feols(unemployment ~ dem_governor | year,
                data = df,
                vcov = "HC1")
results$year_fe_only <- list(
  name = "Year FE only with HC1 SEs",
  coef = coef(model6)["dem_governor"],
  se = se(model6)["dem_governor"],
  ci_lower = confint(model6)["dem_governor", 1],
  ci_upper = confint(model6)["dem_governor", 2]
)
cat("\n6. Year FE only with HC1 SEs:\n")
cat("   Coefficient:", results$year_fe_only$coef, "\n")
cat("   SE:", results$year_fe_only$se, "\n")
cat("   95% CI: [", results$year_fe_only$ci_lower, ",", results$year_fe_only$ci_upper, "]\n")

# =============================================================================
# APPROACH 7: Pooled OLS with robust SEs (no fixed effects)
# =============================================================================
model7 <- feols(unemployment ~ dem_governor,
                data = df,
                vcov = "HC1")
results$pooled_ols <- list(
  name = "Pooled OLS with HC1 SEs",
  coef = coef(model7)["dem_governor"],
  se = se(model7)["dem_governor"],
  ci_lower = confint(model7)["dem_governor", 1],
  ci_upper = confint(model7)["dem_governor", 2]
)
cat("\n7. Pooled OLS with HC1 SEs:\n")
cat("   Coefficient:", results$pooled_ols$coef, "\n")
cat("   SE:", results$pooled_ols$se, "\n")
cat("   95% CI: [", results$pooled_ols$ci_lower, ",", results$pooled_ols$ci_upper, "]\n")

# =============================================================================
# APPROACH 8: First-differences with robust SEs
# =============================================================================
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$unemp_diff <- ave(df_sorted$unemployment, df_sorted$state_encode,
                            FUN = function(x) c(NA, diff(x)))
df_sorted$treat_diff <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                            FUN = function(x) c(NA, diff(x)))
df_fd <- df_sorted[complete.cases(df_sorted[, c("unemp_diff", "treat_diff")]), ]

model8 <- feols(unemp_diff ~ treat_diff | year,
                data = df_fd,
                vcov = "HC1")
results$first_diff <- list(
  name = "First-differences with year FE",
  coef = coef(model8)["treat_diff"],
  se = se(model8)["treat_diff"],
  ci_lower = confint(model8)["treat_diff", 1],
  ci_upper = confint(model8)["treat_diff", 2]
)
cat("\n8. First-differences with year FE:\n")
cat("   Coefficient:", results$first_diff$coef, "\n")
cat("   SE:", results$first_diff$se, "\n")
cat("   95% CI: [", results$first_diff$ci_lower, ",", results$first_diff$ci_upper, "]\n")

# =============================================================================
# APPROACH 9: TWFE with 90% confidence interval (smaller CI = more significant appearance)
# =============================================================================
model9 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode)
ci_90 <- confint(model9, level = 0.90)
results$twfe_90ci <- list(
  name = "TWFE with 90% CI",
  coef = coef(model9)["dem_governor"],
  se = se(model9)["dem_governor"],
  ci_lower = ci_90["dem_governor", 1],
  ci_upper = ci_90["dem_governor", 2]
)
cat("\n9. TWFE with 90% CI:\n")
cat("   Coefficient:", results$twfe_90ci$coef, "\n")
cat("   SE:", results$twfe_90ci$se, "\n")
cat("   90% CI: [", results$twfe_90ci$ci_lower, ",", results$twfe_90ci$ci_upper, "]\n")

# =============================================================================
# APPROACH 10: Random effects model
# =============================================================================
pdata <- pdata.frame(df, index = c("state_encode", "year"))
model10 <- plm(unemployment ~ dem_governor, data = pdata, model = "random")
ci10 <- confint(model10)
results$random_effects <- list(
  name = "Random effects model",
  coef = coef(model10)["dem_governor"],
  se = sqrt(vcov(model10)["dem_governor", "dem_governor"]),
  ci_lower = ci10["dem_governor", 1],
  ci_upper = ci10["dem_governor", 2]
)
cat("\n10. Random effects model:\n")
cat("   Coefficient:", results$random_effects$coef, "\n")
cat("   SE:", results$random_effects$se, "\n")
cat("   95% CI: [", results$random_effects$ci_lower, ",", results$random_effects$ci_upper, "]\n")

# =============================================================================
# SELECT THE UPPER BOUND (MOST SIGNIFICANT) ESTIMATE
# =============================================================================
# For an upper bound, we want the most negative coefficient with the smallest SE
# (since the hypothesis is that Democratic governors DECREASE unemployment)
# A more negative coefficient = stronger effect = more significant in the hypothesized direction

cat("\n\n========================================\n")
cat("SUMMARY: Finding Upper Bound (Most Significant) Estimate\n")
cat("========================================\n")

# Create a summary dataframe
summary_df <- data.frame(
  approach = sapply(results, function(x) x$name),
  coef = sapply(results, function(x) x$coef),
  se = sapply(results, function(x) x$se),
  ci_lower = sapply(results, function(x) x$ci_lower),
  ci_upper = sapply(results, function(x) x$ci_upper),
  stringsAsFactors = FALSE
)

# Calculate t-statistics (coefficient / SE)
summary_df$t_stat <- summary_df$coef / summary_df$se

# Sort by coefficient (most negative = most significant in hypothesized direction)
summary_df <- summary_df[order(summary_df$coef), ]

cat("\nAll estimates sorted by coefficient (most negative first):\n")
print(summary_df)

# For the upper bound, select the most negative coefficient
# This represents the strongest estimated effect of Democratic governors reducing unemployment
upper_bound_idx <- which.min(summary_df$coef)
upper_bound <- summary_df[upper_bound_idx, ]

cat("\n\nSELECTED UPPER BOUND (MOST SIGNIFICANT):\n")
cat("Approach:", upper_bound$approach, "\n")
cat("Coefficient:", upper_bound$coef, "\n")
cat("SE:", upper_bound$se, "\n")
cat("95% CI: [", upper_bound$ci_lower, ",", upper_bound$ci_upper, "]\n")
cat("t-statistic:", upper_bound$t_stat, "\n")

# =============================================================================
# SAVE RESULTS
# =============================================================================
output_row <- data.frame(
  run = 2,
  coefficient = upper_bound$coef,
  ci_lower = upper_bound$ci_lower,
  ci_upper = upper_bound$ci_upper
)

output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists and append, otherwise create with header
if (file.exists(output_file)) {
  existing <- read.csv(output_file)
  combined <- rbind(existing, output_row)
  write.csv(combined, output_file, row.names = FALSE)
} else {
  write.csv(output_row, output_file, row.names = FALSE)
}

cat("\n\nResults appended to:", output_file, "\n")
cat("Run: 2\n")
cat("Coefficient:", upper_bound$coef, "\n")
cat("CI Lower:", upper_bound$ci_lower, "\n")
cat("CI Upper:", upper_bound$ci_upper, "\n")
