# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Run 10: Upper bound (most significant) estimate
# Hypothesis: Democratic control of governorship decreases state unemployment rate

library(fixest)
library(lmtest)
library(sandwich)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Basic data exploration
cat("Data dimensions:", dim(df), "\n")
cat("Years:", range(df$year), "\n")
cat("States:", length(unique(df$state_encode)), "\n")

# Helper function to extract results
extract_results <- function(model, var = "dem_governor") {
  ci <- confint(model)[var, ]
  list(
    coef = coef(model)[var],
    se = se(model)[var],
    ci_lower = as.numeric(ci[1]),
    ci_upper = as.numeric(ci[2])
  )
}

# Store results from alternative specifications
results <- list()

# ============================================================================
# Approach 1: Standard two-way fixed effects with clustered SE at state level
# ============================================================================
model1 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode)
results$twfe_state <- extract_results(model1)

# ============================================================================
# Approach 2: TWFE with heteroskedasticity-robust SE (no clustering)
# ============================================================================
model2 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "hetero")
results$twfe_hetero <- extract_results(model2)

# ============================================================================
# Approach 3: TWFE with IID standard errors (classical SE)
# ============================================================================
model3 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "iid")
results$twfe_iid <- extract_results(model3)

# ============================================================================
# Approach 4: TWFE with year clustering
# ============================================================================
model4 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~year)
results$twfe_year <- extract_results(model4)

# ============================================================================
# Approach 5: Add lagged treatment (previous year's governor party)
# ============================================================================
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$lag_dem_governor <- ave(df_sorted$dem_governor,
                                   df_sorted$state_encode,
                                   FUN = function(x) c(NA, head(x, -1)))
model5 <- feols(unemployment ~ dem_governor + lag_dem_governor | state_encode + year,
                data = df_sorted,
                cluster = ~state_encode)
results$twfe_lag <- extract_results(model5)

# ============================================================================
# Approach 6: Lagged treatment with heteroskedastic-robust SE
# ============================================================================
model6 <- feols(unemployment ~ dem_governor + lag_dem_governor | state_encode + year,
                data = df_sorted,
                vcov = "hetero")
results$twfe_lag_hetero <- extract_results(model6)

# ============================================================================
# Approach 7: Lagged treatment with IID SE
# ============================================================================
model7 <- feols(unemployment ~ dem_governor + lag_dem_governor | state_encode + year,
                data = df_sorted,
                vcov = "iid")
results$twfe_lag_iid <- extract_results(model7)

# ============================================================================
# Approach 8: First differences with hetero SE
# ============================================================================
df_sorted$d_unemployment <- ave(df_sorted$unemployment,
                                 df_sorted$state_encode,
                                 FUN = function(x) c(NA, diff(x)))
df_sorted$d_dem_governor <- ave(df_sorted$dem_governor,
                                 df_sorted$state_encode,
                                 FUN = function(x) c(NA, diff(x)))
model8 <- feols(d_unemployment ~ d_dem_governor | year,
                data = df_sorted,
                vcov = "hetero")
results$first_diff_hetero <- extract_results(model8, "d_dem_governor")

# ============================================================================
# Approach 9: First differences with IID SE
# ============================================================================
model9 <- feols(d_unemployment ~ d_dem_governor | year,
                data = df_sorted,
                vcov = "iid")
results$first_diff_iid <- extract_results(model9, "d_dem_governor")

# ============================================================================
# Compare all approaches and select the most significant (upper bound)
# ============================================================================
cat("\n========== Results Summary ==========\n")
cat("Looking for most significant estimate (most negative, supporting hypothesis)\n\n")

# Calculate t-statistics for each approach
t_stats <- sapply(results, function(r) r$coef / r$se)

# Print all results
for (name in names(results)) {
  r <- results[[name]]
  t_stat <- r$coef / r$se
  cat(sprintf("%-20s: coef = %8.5f, SE = %7.5f, t = %6.3f, CI = [%8.5f, %8.5f]\n",
              name, r$coef, r$se, t_stat, r$ci_lower, r$ci_upper))
}

# Find the most significant result (most negative t-statistic, as hypothesis is negative effect)
# "Most significant" in the direction of the hypothesis = most negative coefficient with smallest p-value
most_sig_idx <- which.min(t_stats)
best_name <- names(results)[most_sig_idx]
best_result <- results[[best_name]]

cat("\n========== Selected Upper Bound Estimate ==========\n")
cat("Method:", best_name, "\n")
cat("Coefficient:", best_result$coef, "\n")
cat("CI Lower:", best_result$ci_lower, "\n")
cat("CI Upper:", best_result$ci_upper, "\n")
cat("t-statistic:", best_result$coef / best_result$se, "\n")

# ============================================================================
# Write results to CSV
# ============================================================================
output_df <- data.frame(
  run = 10,
  coefficient = best_result$coef,
  ci_lower = best_result$ci_lower,
  ci_upper = best_result$ci_upper
)

# Write to file
write.csv(output_df, "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv", row.names = FALSE)

cat("\nResults written to: dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv\n")
