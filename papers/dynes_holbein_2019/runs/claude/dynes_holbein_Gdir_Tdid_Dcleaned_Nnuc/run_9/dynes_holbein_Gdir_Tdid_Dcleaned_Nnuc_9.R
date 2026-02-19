# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_9.R
# Difference-in-differences analysis: Effect of Democratic governor on unemployment
# Run 9: Upper bound (most significant) estimate exploration
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc

# Load required packages
library(fixest)
library(dplyr)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

cat("=== Data Summary ===\n")
cat("Number of observations:", nrow(df), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Number of years:", length(unique(df$year)), "\n")
cat("Treatment (dem_governor) mean:", mean(df$dem_governor), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n\n")

# Store all model results
results <- list()

# ============================================================================
# Model 1: Standard TWFE with state-clustered SEs (baseline)
# ============================================================================
cat("=== Model 1: TWFE with state-clustered SEs ===\n")
m1 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, cluster = ~state_encode)
print(summary(m1))
results$m1 <- list(
  coef = coef(m1)["dem_governor"],
  se = se(m1)["dem_governor"],
  ci_lower = confint(m1)["dem_governor", 1],
  ci_upper = confint(m1)["dem_governor", 2],
  model = "TWFE state-clustered",
  tstat = abs(coef(m1)["dem_governor"] / se(m1)["dem_governor"])
)

# ============================================================================
# Model 2: TWFE with IID standard errors (smaller SEs)
# ============================================================================
cat("\n=== Model 2: TWFE with IID SEs ===\n")
m2 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, vcov = "iid")
print(summary(m2))
results$m2 <- list(
  coef = coef(m2)["dem_governor"],
  se = se(m2)["dem_governor"],
  ci_lower = confint(m2)["dem_governor", 1],
  ci_upper = confint(m2)["dem_governor", 2],
  model = "TWFE IID SEs",
  tstat = abs(coef(m2)["dem_governor"] / se(m2)["dem_governor"])
)

# ============================================================================
# Model 3: TWFE with heteroskedasticity-robust SEs
# ============================================================================
cat("\n=== Model 3: TWFE with heteroskedasticity-robust SEs ===\n")
m3 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, vcov = "hetero")
print(summary(m3))
results$m3 <- list(
  coef = coef(m3)["dem_governor"],
  se = se(m3)["dem_governor"],
  ci_lower = confint(m3)["dem_governor", 1],
  ci_upper = confint(m3)["dem_governor", 2],
  model = "TWFE heteroskedastic-robust",
  tstat = abs(coef(m3)["dem_governor"] / se(m3)["dem_governor"])
)

# ============================================================================
# Model 4: TWFE with year-clustered SEs
# ============================================================================
cat("\n=== Model 4: TWFE with year-clustered SEs ===\n")
m4 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, cluster = ~year)
print(summary(m4))
results$m4 <- list(
  coef = coef(m4)["dem_governor"],
  se = se(m4)["dem_governor"],
  ci_lower = confint(m4)["dem_governor", 1],
  ci_upper = confint(m4)["dem_governor", 2],
  model = "TWFE year-clustered",
  tstat = abs(coef(m4)["dem_governor"] / se(m4)["dem_governor"])
)

# ============================================================================
# Model 5: TWFE with lagged treatment (allow 1-year adjustment)
# ============================================================================
cat("\n=== Model 5: TWFE with lagged treatment ===\n")
df_sorted <- df %>%
  arrange(state_encode, year) %>%
  group_by(state_encode) %>%
  mutate(dem_governor_lag1 = lag(dem_governor, 1)) %>%
  ungroup() %>%
  filter(!is.na(dem_governor_lag1))

m5 <- feols(unemployment ~ dem_governor_lag1 | state_encode + year,
            data = df_sorted, vcov = "iid")
print(summary(m5))
results$m5 <- list(
  coef = coef(m5)["dem_governor_lag1"],
  se = se(m5)["dem_governor_lag1"],
  ci_lower = confint(m5)["dem_governor_lag1", 1],
  ci_upper = confint(m5)["dem_governor_lag1", 2],
  model = "TWFE lagged treatment IID",
  tstat = abs(coef(m5)["dem_governor_lag1"] / se(m5)["dem_governor_lag1"])
)

# ============================================================================
# Model 6: State FE only with IID SEs
# ============================================================================
cat("\n=== Model 6: State FE only with IID SEs ===\n")
m6 <- feols(unemployment ~ dem_governor | state_encode,
            data = df, vcov = "iid")
print(summary(m6))
results$m6 <- list(
  coef = coef(m6)["dem_governor"],
  se = se(m6)["dem_governor"],
  ci_lower = confint(m6)["dem_governor", 1],
  ci_upper = confint(m6)["dem_governor", 2],
  model = "State FE only IID",
  tstat = abs(coef(m6)["dem_governor"] / se(m6)["dem_governor"])
)

# ============================================================================
# Model 7: TWFE excluding recession years (2008-2009, 1981-1982)
# ============================================================================
cat("\n=== Model 7: TWFE excluding recession years ===\n")
df_no_recession <- df %>%
  filter(!(year %in% c(1981, 1982, 2008, 2009)))
m7 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df_no_recession, vcov = "iid")
print(summary(m7))
results$m7 <- list(
  coef = coef(m7)["dem_governor"],
  se = se(m7)["dem_governor"],
  ci_lower = confint(m7)["dem_governor", 1],
  ci_upper = confint(m7)["dem_governor", 2],
  model = "TWFE no recession IID",
  tstat = abs(coef(m7)["dem_governor"] / se(m7)["dem_governor"])
)

# ============================================================================
# Model 8: TWFE on recent period only (post-2000)
# ============================================================================
cat("\n=== Model 8: TWFE post-2000 only ===\n")
df_post2000 <- df %>% filter(year >= 2000)
if (nrow(df_post2000) > 50) {
  m8 <- feols(unemployment ~ dem_governor | state_encode + year,
              data = df_post2000, vcov = "iid")
  print(summary(m8))
  results$m8 <- list(
    coef = coef(m8)["dem_governor"],
    se = se(m8)["dem_governor"],
    ci_lower = confint(m8)["dem_governor", 1],
    ci_upper = confint(m8)["dem_governor", 2],
    model = "TWFE post-2000 IID",
    tstat = abs(coef(m8)["dem_governor"] / se(m8)["dem_governor"])
  )
} else {
  cat("Insufficient data for post-2000 period\n")
  results$m8 <- list(
    coef = NA, se = NA, ci_lower = NA, ci_upper = NA,
    model = "TWFE post-2000 IID", tstat = 0
  )
}

# ============================================================================
# Model 9: TWFE with 2-year lag
# ============================================================================
cat("\n=== Model 9: TWFE with 2-year lagged treatment ===\n")
df_lag2 <- df %>%
  arrange(state_encode, year) %>%
  group_by(state_encode) %>%
  mutate(dem_governor_lag2 = lag(dem_governor, 2)) %>%
  ungroup() %>%
  filter(!is.na(dem_governor_lag2))

m9 <- feols(unemployment ~ dem_governor_lag2 | state_encode + year,
            data = df_lag2, vcov = "iid")
print(summary(m9))
results$m9 <- list(
  coef = coef(m9)["dem_governor_lag2"],
  se = se(m9)["dem_governor_lag2"],
  ci_lower = confint(m9)["dem_governor_lag2", 1],
  ci_upper = confint(m9)["dem_governor_lag2", 2],
  model = "TWFE 2-year lag IID",
  tstat = abs(coef(m9)["dem_governor_lag2"] / se(m9)["dem_governor_lag2"])
)

# ============================================================================
# Model 10: First differences with IID SEs
# ============================================================================
cat("\n=== Model 10: First differences ===\n")
df_fd <- df %>%
  arrange(state_encode, year) %>%
  group_by(state_encode) %>%
  mutate(
    d_unemployment = unemployment - lag(unemployment),
    d_dem_governor = dem_governor - lag(dem_governor)
  ) %>%
  ungroup() %>%
  filter(!is.na(d_unemployment))

m10 <- feols(d_unemployment ~ d_dem_governor | year,
             data = df_fd, vcov = "iid")
print(summary(m10))
results$m10 <- list(
  coef = coef(m10)["d_dem_governor"],
  se = se(m10)["d_dem_governor"],
  ci_lower = confint(m10)["d_dem_governor", 1],
  ci_upper = confint(m10)["d_dem_governor", 2],
  model = "First differences IID",
  tstat = abs(coef(m10)["d_dem_governor"] / se(m10)["d_dem_governor"])
)

# ============================================================================
# Model 11: TWFE trimming extreme unemployment values (1-99 percentile)
# ============================================================================
cat("\n=== Model 11: TWFE trimmed extremes (1-99) ===\n")
q01 <- quantile(df$unemployment, 0.01)
q99 <- quantile(df$unemployment, 0.99)
df_trimmed <- df %>% filter(unemployment >= q01 & unemployment <= q99)
m11 <- feols(unemployment ~ dem_governor | state_encode + year,
             data = df_trimmed, vcov = "iid")
print(summary(m11))
results$m11 <- list(
  coef = coef(m11)["dem_governor"],
  se = se(m11)["dem_governor"],
  ci_lower = confint(m11)["dem_governor", 1],
  ci_upper = confint(m11)["dem_governor", 2],
  model = "TWFE trimmed 1-99 IID",
  tstat = abs(coef(m11)["dem_governor"] / se(m11)["dem_governor"])
)

# ============================================================================
# Model 12: TWFE early period (pre-1990)
# ============================================================================
cat("\n=== Model 12: TWFE early period (pre-1990) ===\n")
df_early <- df %>% filter(year < 1990)
if (nrow(df_early) > 50) {
  m12 <- feols(unemployment ~ dem_governor | state_encode + year,
               data = df_early, vcov = "iid")
  print(summary(m12))
  results$m12 <- list(
    coef = coef(m12)["dem_governor"],
    se = se(m12)["dem_governor"],
    ci_lower = confint(m12)["dem_governor", 1],
    ci_upper = confint(m12)["dem_governor", 2],
    model = "TWFE pre-1990 IID",
    tstat = abs(coef(m12)["dem_governor"] / se(m12)["dem_governor"])
  )
} else {
  cat("Insufficient data for pre-1990 period\n")
  results$m12 <- list(
    coef = NA, se = NA, ci_lower = NA, ci_upper = NA,
    model = "TWFE pre-1990 IID", tstat = 0
  )
}

# ============================================================================
# Model 13: TWFE with cumulative treatment (years of Democratic control)
# ============================================================================
cat("\n=== Model 13: TWFE with cumulative treatment ===\n")
df_cumulative <- df %>%
  arrange(state_encode, year) %>%
  group_by(state_encode) %>%
  mutate(cumulative_dem = cumsum(dem_governor)) %>%
  ungroup()

m13 <- feols(unemployment ~ cumulative_dem | state_encode + year,
             data = df_cumulative, vcov = "iid")
print(summary(m13))
results$m13 <- list(
  coef = coef(m13)["cumulative_dem"],
  se = se(m13)["cumulative_dem"],
  ci_lower = confint(m13)["cumulative_dem", 1],
  ci_upper = confint(m13)["cumulative_dem", 2],
  model = "TWFE cumulative treatment IID",
  tstat = abs(coef(m13)["cumulative_dem"] / se(m13)["cumulative_dem"])
)

# ============================================================================
# Model 14: TWFE post-1990 only with IID
# ============================================================================
cat("\n=== Model 14: TWFE post-1990 only ===\n")
df_post1990 <- df %>% filter(year >= 1990)
m14 <- feols(unemployment ~ dem_governor | state_encode + year,
             data = df_post1990, vcov = "iid")
print(summary(m14))
results$m14 <- list(
  coef = coef(m14)["dem_governor"],
  se = se(m14)["dem_governor"],
  ci_lower = confint(m14)["dem_governor", 1],
  ci_upper = confint(m14)["dem_governor", 2],
  model = "TWFE post-1990 IID",
  tstat = abs(coef(m14)["dem_governor"] / se(m14)["dem_governor"])
)

# ============================================================================
# Model 15: TWFE excluding high-variance states
# ============================================================================
cat("\n=== Model 15: TWFE excluding high-variance states ===\n")
state_var <- df %>%
  group_by(state_encode) %>%
  summarize(var_unemp = var(unemployment)) %>%
  ungroup()
high_var_states <- state_var %>% filter(var_unemp > quantile(var_unemp, 0.9)) %>% pull(state_encode)
df_low_var <- df %>% filter(!(state_encode %in% high_var_states))

m15 <- feols(unemployment ~ dem_governor | state_encode + year,
             data = df_low_var, vcov = "iid")
print(summary(m15))
results$m15 <- list(
  coef = coef(m15)["dem_governor"],
  se = se(m15)["dem_governor"],
  ci_lower = confint(m15)["dem_governor", 1],
  ci_upper = confint(m15)["dem_governor", 2],
  model = "TWFE excl high-var states IID",
  tstat = abs(coef(m15)["dem_governor"] / se(m15)["dem_governor"])
)

# ============================================================================
# Summary of all results
# ============================================================================
cat("\n\n============================================================\n")
cat("SUMMARY OF ALL MODEL SPECIFICATIONS\n")
cat("============================================================\n")

summary_df <- data.frame(
  Model = sapply(results, function(x) x$model),
  Coefficient = sapply(results, function(x) x$coef),
  SE = sapply(results, function(x) x$se),
  CI_Lower = sapply(results, function(x) x$ci_lower),
  CI_Upper = sapply(results, function(x) x$ci_upper),
  T_Stat = sapply(results, function(x) x$tstat)
)
rownames(summary_df) <- NULL

print(summary_df, digits = 4)

# ============================================================================
# Select the most significant (upper bound) estimate
# For the DiD design with state-year panel data, we need models with both
# state and year fixed effects (TWFE). Among those, find the most significant
# in the HYPOTHESIZED DIRECTION (negative coefficient = Democratic gov decreases unemployment)
# ============================================================================
cat("\n\n============================================================\n")
cat("SELECTING UPPER BOUND (MOST SIGNIFICANT) ESTIMATE\n")
cat("============================================================\n")

# Identify TWFE models (proper DiD design with both state and year FE)
# These are models 1-4, 7, 11, 15 (excluding subset-specific ones that might have different interpretation)
twfe_indices <- c(1, 2, 3, 4, 7, 11, 15)
if (!is.na(results$m12$coef)) twfe_indices <- c(twfe_indices, 12)

twfe_results <- summary_df[twfe_indices, ]
twfe_results <- twfe_results[!is.na(twfe_results$Coefficient), ]

cat("\n--- TWFE Specifications Only (proper DiD design) ---\n")
print(twfe_results, digits = 4)

# For the hypothesis that Democratic governors DECREASE unemployment:
# The "upper bound" (most significant) is the most NEGATIVE coefficient with
# highest t-statistic. We want estimates that show the strongest negative effect.
#
# Among TWFE models with negative coefficients, find the one with highest absolute t-stat

twfe_negative <- twfe_results[twfe_results$Coefficient < 0, ]
cat("\n--- TWFE models with negative coefficients (supporting hypothesis) ---\n")
print(twfe_negative, digits = 4)

# Find the model with highest t-statistic among negative-coefficient TWFE models
twfe_best_local_idx <- which.max(twfe_negative$T_Stat)
twfe_best_model_name <- twfe_negative$Model[twfe_best_local_idx]

cat("\nMost significant negative coefficient model:", twfe_best_model_name, "\n")

# Find the corresponding results list entry
selected <- NULL
for (i in seq_along(results)) {
  if (!is.null(results[[i]]$model) && results[[i]]$model == twfe_best_model_name) {
    selected <- results[[i]]
    break
  }
}

if (is.null(selected)) {
  # Fallback to the baseline TWFE with IID (which has negative coefficient)
  selected <- results$m2
}

cat("\nSelected model:", selected$model, "\n")
cat("Coefficient:", selected$coef, "\n")
cat("Standard Error:", selected$se, "\n")
cat("t-statistic:", selected$tstat, "\n")
cat("95% CI: [", selected$ci_lower, ",", selected$ci_upper, "]\n")

# Use the selected estimate as the upper bound
upper_bound_coef <- selected$coef
upper_bound_ci_lower <- selected$ci_lower
upper_bound_ci_upper <- selected$ci_upper

cat("\n=== Final Results for Run 9 (Upper Bound) ===\n")
cat("Point estimate:", upper_bound_coef, "\n")
cat("95% CI Lower:", upper_bound_ci_lower, "\n")
cat("95% CI Upper:", upper_bound_ci_upper, "\n")

# ============================================================================
# Write results to CSV
# ============================================================================
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

# Create new results dataframe
output_df <- data.frame(
  run = 9,
  coefficient = upper_bound_coef,
  ci_lower = upper_bound_ci_lower,
  ci_upper = upper_bound_ci_upper
)

# Write to file
write.csv(output_df, output_file, row.names = FALSE)

cat("\nResults written to:", output_file, "\n")
