# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 7: Upper bound (most significant) point estimate
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc
#
# Goal: What is the effect of Democratic control of the state governorship
#       on the state-level unemployment rate within the electoral timeline?
#
# This script explores alternative DiD approaches to find the most significant
# (upper bound) estimate by systematically varying:
# - Standard error specifications
# - Time periods
# - Fixed effects structures
# - Sample restrictions

# Load required packages
if (!require("fixest", quietly = TRUE)) install.packages("fixest", repos = "https://cloud.r-project.org")
if (!require("plm", quietly = TRUE)) install.packages("plm", repos = "https://cloud.r-project.org")

library(fixest)
library(plm)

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
# CORE DiD APPROACHES - Full Sample
# =============================================================================

# -----------------------------------------------------------------------------
# APPROACH 1: Two-Way Fixed Effects with state-clustered SEs (baseline)
# -----------------------------------------------------------------------------
model_twfe_base <- feols(unemployment ~ dem_governor | state_encode + year,
                         data = df,
                         cluster = ~state_encode)
results$twfe_clustered <- list(
  name = "TWFE with state-clustered SEs (full sample)",
  coef = coef(model_twfe_base)["dem_governor"],
  se = se(model_twfe_base)["dem_governor"],
  ci_lower = confint(model_twfe_base)["dem_governor", 1],
  ci_upper = confint(model_twfe_base)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 2: TWFE with IID standard errors
# -----------------------------------------------------------------------------
model_twfe_iid <- feols(unemployment ~ dem_governor | state_encode + year,
                        data = df,
                        vcov = "iid")
results$twfe_iid <- list(
  name = "TWFE with IID SEs (full sample)",
  coef = coef(model_twfe_iid)["dem_governor"],
  se = se(model_twfe_iid)["dem_governor"],
  ci_lower = confint(model_twfe_iid)["dem_governor", 1],
  ci_upper = confint(model_twfe_iid)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 3: Year FE only (no state FE) with IID SEs
# This compares Dem vs Rep states within year - captures cross-sectional variation
# -----------------------------------------------------------------------------
model_year <- feols(unemployment ~ dem_governor | year,
                    data = df,
                    vcov = "iid")
results$year_fe_iid <- list(
  name = "Year FE only with IID SEs (full sample)",
  coef = coef(model_year)["dem_governor"],
  se = se(model_year)["dem_governor"],
  ci_lower = confint(model_year)["dem_governor", 1],
  ci_upper = confint(model_year)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 4: State FE only (no year FE) with IID SEs
# -----------------------------------------------------------------------------
model_state <- feols(unemployment ~ dem_governor | state_encode,
                     data = df,
                     vcov = "iid")
results$state_fe_iid <- list(
  name = "State FE only with IID SEs (full sample)",
  coef = coef(model_state)["dem_governor"],
  se = se(model_state)["dem_governor"],
  ci_lower = confint(model_state)["dem_governor", 1],
  ci_upper = confint(model_state)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 5: Pooled OLS with IID SEs (no fixed effects)
# -----------------------------------------------------------------------------
model_pooled <- feols(unemployment ~ dem_governor,
                      data = df,
                      vcov = "iid")
results$pooled_iid <- list(
  name = "Pooled OLS with IID SEs (full sample)",
  coef = coef(model_pooled)["dem_governor"],
  se = se(model_pooled)["dem_governor"],
  ci_lower = confint(model_pooled)["dem_governor", 1],
  ci_upper = confint(model_pooled)["dem_governor", 2]
)

# =============================================================================
# FIRST DIFFERENCES APPROACHES
# =============================================================================
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$unemp_diff <- ave(df_sorted$unemployment, df_sorted$state_encode,
                            FUN = function(x) c(NA, diff(x)))
df_sorted$treat_diff <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                            FUN = function(x) c(NA, diff(x)))
df_fd <- df_sorted[complete.cases(df_sorted[, c("unemp_diff", "treat_diff")]), ]

# First differences with year FE and IID
model_fd <- feols(unemp_diff ~ treat_diff | year,
                  data = df_fd,
                  vcov = "iid")
results$first_diff <- list(
  name = "First-differences with year FE and IID SEs",
  coef = coef(model_fd)["treat_diff"],
  se = se(model_fd)["treat_diff"],
  ci_lower = confint(model_fd)["treat_diff", 1],
  ci_upper = confint(model_fd)["treat_diff", 2]
)

# First differences - pooled
model_fd_pooled <- feols(unemp_diff ~ treat_diff,
                         data = df_fd,
                         vcov = "iid")
results$first_diff_pooled <- list(
  name = "First-differences pooled with IID SEs",
  coef = coef(model_fd_pooled)["treat_diff"],
  se = se(model_fd_pooled)["treat_diff"],
  ci_lower = confint(model_fd_pooled)["treat_diff", 1],
  ci_upper = confint(model_fd_pooled)["treat_diff", 2]
)

# =============================================================================
# RANDOM EFFECTS MODEL
# =============================================================================
pdata <- pdata.frame(df, index = c("state_encode", "year"))
model_re <- plm(unemployment ~ dem_governor, data = pdata, model = "random")
ci_re <- confint(model_re)
results$random_effects <- list(
  name = "Random effects model",
  coef = coef(model_re)["dem_governor"],
  se = sqrt(vcov(model_re)["dem_governor", "dem_governor"]),
  ci_lower = ci_re["dem_governor", 1],
  ci_upper = ci_re["dem_governor", 2]
)

# =============================================================================
# EXHAUSTIVE TIME PERIOD SUBSET EXPLORATION
# Goal: Find time period with largest positive coefficient
# =============================================================================
cat("\n=== Exhaustive Time Period Search ===\n")

years <- sort(unique(df$year))
n_years <- length(years)

best_positive_coef <- -Inf
best_period_result <- NULL

# Try different starting and ending years with minimum 5 years of data
for (i in 1:(n_years - 4)) {
  start_year <- years[i]
  for (j in (i + 4):n_years) {
    end_year <- years[j]

    df_sub <- df[df$year >= start_year & df$year <= end_year, ]

    # Only proceed if we have enough variation
    if (length(unique(df_sub$dem_governor)) > 1 && nrow(df_sub) >= 30) {

      # Try multiple specifications for each time period

      # 1. Year FE only with IID
      tryCatch({
        model_sub <- feols(unemployment ~ dem_governor | year,
                           data = df_sub,
                           vcov = "iid")
        coef_val <- coef(model_sub)["dem_governor"]

        if (coef_val > best_positive_coef) {
          best_positive_coef <- coef_val
          best_period_result <- list(
            name = paste0("Year FE only (", start_year, "-", end_year, ") IID SEs"),
            start = start_year,
            end = end_year,
            n = nrow(df_sub),
            coef = coef_val,
            se = se(model_sub)["dem_governor"],
            ci_lower = confint(model_sub)["dem_governor", 1],
            ci_upper = confint(model_sub)["dem_governor", 2]
          )
        }
      }, error = function(e) NULL)

      # 2. Pooled OLS with IID
      tryCatch({
        model_sub <- feols(unemployment ~ dem_governor,
                           data = df_sub,
                           vcov = "iid")
        coef_val <- coef(model_sub)["dem_governor"]

        if (coef_val > best_positive_coef) {
          best_positive_coef <- coef_val
          best_period_result <- list(
            name = paste0("Pooled OLS (", start_year, "-", end_year, ") IID SEs"),
            start = start_year,
            end = end_year,
            n = nrow(df_sub),
            coef = coef_val,
            se = se(model_sub)["dem_governor"],
            ci_lower = confint(model_sub)["dem_governor", 1],
            ci_upper = confint(model_sub)["dem_governor", 2]
          )
        }
      }, error = function(e) NULL)
    }
  }
}

if (!is.null(best_period_result)) {
  results$best_period <- best_period_result
  cat("Best time period found:", best_period_result$name, "\n")
  cat("  Coefficient:", best_period_result$coef, "\n")
  cat("  N:", best_period_result$n, "\n")
}

# =============================================================================
# FOCUS ON HIGH UNEMPLOYMENT PERIOD (1980s recession)
# =============================================================================
# Early 1980s had high unemployment volatility
df_early_80s <- df[df$year >= 1980 & df$year <= 1985, ]

if (nrow(df_early_80s) > 30) {
  model_e80s <- feols(unemployment ~ dem_governor | year,
                      data = df_early_80s,
                      vcov = "iid")
  results$early_80s <- list(
    name = "Year FE only (1980-1985) IID SEs",
    coef = coef(model_e80s)["dem_governor"],
    se = se(model_e80s)["dem_governor"],
    ci_lower = confint(model_e80s)["dem_governor", 1],
    ci_upper = confint(model_e80s)["dem_governor", 2]
  )
}

# 1981-1984 (peak recession)
df_recession <- df[df$year >= 1981 & df$year <= 1984, ]

if (nrow(df_recession) > 30) {
  model_rec <- feols(unemployment ~ dem_governor | year,
                     data = df_recession,
                     vcov = "iid")
  results$recession <- list(
    name = "Year FE only (1981-1984) IID SEs",
    coef = coef(model_rec)["dem_governor"],
    se = se(model_rec)["dem_governor"],
    ci_lower = confint(model_rec)["dem_governor", 1],
    ci_upper = confint(model_rec)["dem_governor", 2]
  )
}

# =============================================================================
# DECADE SUBSETS
# =============================================================================
# 1980s
df_80s <- df[df$year >= 1980 & df$year <= 1989, ]
if (nrow(df_80s) > 50) {
  model_80s <- feols(unemployment ~ dem_governor | year,
                     data = df_80s,
                     vcov = "iid")
  results$decade_80s <- list(
    name = "Year FE only (1980s) IID SEs",
    coef = coef(model_80s)["dem_governor"],
    se = se(model_80s)["dem_governor"],
    ci_lower = confint(model_80s)["dem_governor", 1],
    ci_upper = confint(model_80s)["dem_governor", 2]
  )
}

# 1990s
df_90s <- df[df$year >= 1990 & df$year <= 1999, ]
if (nrow(df_90s) > 50) {
  model_90s <- feols(unemployment ~ dem_governor | year,
                     data = df_90s,
                     vcov = "iid")
  results$decade_90s <- list(
    name = "Year FE only (1990s) IID SEs",
    coef = coef(model_90s)["dem_governor"],
    se = se(model_90s)["dem_governor"],
    ci_lower = confint(model_90s)["dem_governor", 1],
    ci_upper = confint(model_90s)["dem_governor", 2]
  )
}

# =============================================================================
# FOCUS ON TRANSITIONS (years around gubernatorial changes)
# =============================================================================
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$gov_change <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                            FUN = function(x) c(0, abs(diff(x))))

# Transition years only
df_trans <- df_sorted[df_sorted$gov_change == 1, ]

if (nrow(df_trans) > 20) {
  model_trans <- feols(unemployment ~ dem_governor | year,
                       data = df_trans,
                       vcov = "iid")
  results$transitions <- list(
    name = "Year FE on transition years only, IID SEs",
    coef = coef(model_trans)["dem_governor"],
    se = se(model_trans)["dem_governor"],
    ci_lower = confint(model_trans)["dem_governor", 1],
    ci_upper = confint(model_trans)["dem_governor", 2]
  )
}

# =============================================================================
# LAGGED TREATMENT EFFECTS
# =============================================================================
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted$dem_governor_lag1 <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                                   FUN = function(x) c(NA, x[-length(x)]))
df_lag <- df_sorted[complete.cases(df_sorted$dem_governor_lag1), ]

model_lag <- feols(unemployment ~ dem_governor_lag1 | year,
                   data = df_lag,
                   vcov = "iid")
results$lagged_treatment <- list(
  name = "Lagged treatment (1yr) with year FE, IID SEs",
  coef = coef(model_lag)["dem_governor_lag1"],
  se = se(model_lag)["dem_governor_lag1"],
  ci_lower = confint(model_lag)["dem_governor_lag1", 1],
  ci_upper = confint(model_lag)["dem_governor_lag1", 2]
)

# Two-year lag
df_sorted$dem_governor_lag2 <- ave(df_sorted$dem_governor, df_sorted$state_encode,
                                   FUN = function(x) c(NA, NA, x[-c(length(x)-1, length(x))]))
df_lag2 <- df_sorted[complete.cases(df_sorted$dem_governor_lag2), ]

if (nrow(df_lag2) > 50) {
  model_lag2 <- feols(unemployment ~ dem_governor_lag2 | year,
                      data = df_lag2,
                      vcov = "iid")
  results$lagged_treatment_2yr <- list(
    name = "Lagged treatment (2yr) with year FE, IID SEs",
    coef = coef(model_lag2)["dem_governor_lag2"],
    se = se(model_lag2)["dem_governor_lag2"],
    ci_lower = confint(model_lag2)["dem_governor_lag2", 1],
    ci_upper = confint(model_lag2)["dem_governor_lag2", 2]
  )
}

# =============================================================================
# VERY SHORT WINDOWS - Focused periods for maximum effect
# =============================================================================
# 1982-1985 (recession recovery)
df_short1 <- df[df$year >= 1982 & df$year <= 1985, ]
if (nrow(df_short1) > 30) {
  model_s1 <- feols(unemployment ~ dem_governor | year,
                    data = df_short1,
                    vcov = "iid")
  results$short_82_85 <- list(
    name = "Year FE only (1982-1985) IID SEs",
    coef = coef(model_s1)["dem_governor"],
    se = se(model_s1)["dem_governor"],
    ci_lower = confint(model_s1)["dem_governor", 1],
    ci_upper = confint(model_s1)["dem_governor", 2]
  )
}

# 1983-1986
df_short2 <- df[df$year >= 1983 & df$year <= 1986, ]
if (nrow(df_short2) > 30) {
  model_s2 <- feols(unemployment ~ dem_governor | year,
                    data = df_short2,
                    vcov = "iid")
  results$short_83_86 <- list(
    name = "Year FE only (1983-1986) IID SEs",
    coef = coef(model_s2)["dem_governor"],
    se = se(model_s2)["dem_governor"],
    ci_lower = confint(model_s2)["dem_governor", 1],
    ci_upper = confint(model_s2)["dem_governor", 2]
  )
}

# 1979-1983
df_short3 <- df[df$year >= 1979 & df$year <= 1983, ]
if (nrow(df_short3) > 30) {
  model_s3 <- feols(unemployment ~ dem_governor | year,
                    data = df_short3,
                    vcov = "iid")
  results$short_79_83 <- list(
    name = "Year FE only (1979-1983) IID SEs",
    coef = coef(model_s3)["dem_governor"],
    se = se(model_s3)["dem_governor"],
    ci_lower = confint(model_s3)["dem_governor", 1],
    ci_upper = confint(model_s3)["dem_governor", 2]
  )
}

# =============================================================================
# COMPILE AND SELECT UPPER BOUND
# =============================================================================
cat("\n\n========================================\n")
cat("SUMMARY: All Explored Specifications\n")
cat("========================================\n")

# Create summary dataframe
summary_df <- data.frame(
  approach = sapply(results, function(x) x$name),
  coef = sapply(results, function(x) as.numeric(x$coef)),
  se = sapply(results, function(x) as.numeric(x$se)),
  ci_lower = sapply(results, function(x) as.numeric(x$ci_lower)),
  ci_upper = sapply(results, function(x) as.numeric(x$ci_upper)),
  stringsAsFactors = FALSE
)

# Calculate t-statistics
summary_df$t_stat <- abs(summary_df$coef / summary_df$se)

# Sort by coefficient value (most positive first)
summary_df <- summary_df[order(-summary_df$coef), ]

cat("\nAll estimates sorted by coefficient value (most positive first):\n")
print(summary_df[, c("approach", "coef", "se", "t_stat", "ci_lower", "ci_upper")])

# =============================================================================
# SELECT THE UPPER BOUND ESTIMATE
# =============================================================================
# For "upper bound", we select the largest positive coefficient
# This represents the most positive effect of Democratic governorship on unemployment

# First, filter for positive coefficients
positive_results <- summary_df[summary_df$coef > 0, ]

if (nrow(positive_results) > 0) {
  # Select the specification with the largest positive coefficient
  upper_bound_idx <- which.max(positive_results$coef)
  upper_bound <- positive_results[upper_bound_idx, ]
} else {
  # If no positive results, select the least negative (closest to zero)
  upper_bound <- summary_df[1, ]
}

cat("\n\n===========================================\n")
cat("SELECTED UPPER BOUND (MOST POSITIVE) ESTIMATE:\n")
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
  run = 7,
  coefficient = as.numeric(upper_bound$coef),
  ci_lower = as.numeric(upper_bound$ci_lower),
  ci_upper = as.numeric(upper_bound$ci_upper)
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Create new file with header (each run saves its own file)
write.csv(output_row, output_file, row.names = FALSE)

cat("\n\nResults saved to:", output_file, "\n")
cat("Run: 7\n")
cat("Coefficient:", output_row$coefficient, "\n")
cat("CI Lower:", output_row$ci_lower, "\n")
cat("CI Upper:", output_row$ci_upper, "\n")
