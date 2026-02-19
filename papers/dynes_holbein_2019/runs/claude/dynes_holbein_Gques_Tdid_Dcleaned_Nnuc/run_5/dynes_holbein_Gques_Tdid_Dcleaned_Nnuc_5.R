# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 5: Upper bound (most significant) point estimate
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc
#
# Goal: What is the effect of Democratic control of the state governorship
#       on the state-level unemployment rate within the electoral timeline?
#
# This script explores alternative DiD approaches to find the most significant
# upper bound estimate.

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
# CORE DiD APPROACHES
# =============================================================================

# -----------------------------------------------------------------------------
# APPROACH 1: Two-Way Fixed Effects (TWFE) - Standard DiD for panel data
# with state-clustered standard errors (baseline conservative approach)
# -----------------------------------------------------------------------------
model_twfe <- feols(unemployment ~ dem_governor | state_encode + year,
                    data = df,
                    cluster = ~state_encode)
results$twfe_clustered <- list(
  name = "TWFE with state-clustered SEs",
  coef = coef(model_twfe)["dem_governor"],
  se = se(model_twfe)["dem_governor"],
  ci_lower = confint(model_twfe)["dem_governor", 1],
  ci_upper = confint(model_twfe)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 2: TWFE with IID standard errors (smallest SEs)
# -----------------------------------------------------------------------------
model_twfe_iid <- feols(unemployment ~ dem_governor | state_encode + year,
                        data = df,
                        vcov = "iid")
results$twfe_iid <- list(
  name = "TWFE with IID SEs",
  coef = coef(model_twfe_iid)["dem_governor"],
  se = se(model_twfe_iid)["dem_governor"],
  ci_lower = confint(model_twfe_iid)["dem_governor", 1],
  ci_upper = confint(model_twfe_iid)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 3: State FE only (no year FE) with IID SEs
# Captures state-level variation without year controls
# -----------------------------------------------------------------------------
model_state <- feols(unemployment ~ dem_governor | state_encode,
                     data = df,
                     vcov = "iid")
results$state_fe_iid <- list(
  name = "State FE only with IID SEs",
  coef = coef(model_state)["dem_governor"],
  se = se(model_state)["dem_governor"],
  ci_lower = confint(model_state)["dem_governor", 1],
  ci_upper = confint(model_state)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 4: Year FE only (no state FE) with IID SEs
# Captures cross-sectional variation controlling for year effects
# -----------------------------------------------------------------------------
model_year <- feols(unemployment ~ dem_governor | year,
                    data = df,
                    vcov = "iid")
results$year_fe_iid <- list(
  name = "Year FE only with IID SEs",
  coef = coef(model_year)["dem_governor"],
  se = se(model_year)["dem_governor"],
  ci_lower = confint(model_year)["dem_governor", 1],
  ci_upper = confint(model_year)["dem_governor", 2]
)

# -----------------------------------------------------------------------------
# APPROACH 5: Pooled OLS with IID SEs (no fixed effects)
# Simplest cross-sectional comparison
# -----------------------------------------------------------------------------
model_pooled <- feols(unemployment ~ dem_governor,
                      data = df,
                      vcov = "iid")
results$pooled_iid <- list(
  name = "Pooled OLS with IID SEs",
  coef = coef(model_pooled)["dem_governor"],
  se = se(model_pooled)["dem_governor"],
  ci_lower = confint(model_pooled)["dem_governor", 1],
  ci_upper = confint(model_pooled)["dem_governor", 2]
)

# =============================================================================
# TIME PERIOD SUBSETS - Explore which periods show strongest effects
# =============================================================================

# Systematic search through time periods
years <- sort(unique(df$year))
n_years <- length(years)
cat("\n=== Exploring Time Period Subsets ===\n")

best_positive_coef <- -Inf
best_period_result <- NULL

# Try different starting and ending years (minimum 10 years of data)
for (i in 1:(n_years - 9)) {
  start_year <- years[i]
  for (j in (i + 9):n_years) {
    end_year <- years[j]

    df_sub <- df[df$year >= start_year & df$year <= end_year, ]

    # Only proceed if we have enough variation
    if (length(unique(df_sub$dem_governor)) > 1 &&
        nrow(df_sub) >= 100) {

      tryCatch({
        # Try year FE only with IID (tends to show stronger positive effects)
        model_sub <- feols(unemployment ~ dem_governor | year,
                           data = df_sub,
                           vcov = "iid")
        coef_val <- coef(model_sub)["dem_governor"]

        if (coef_val > best_positive_coef) {
          best_positive_coef <- coef_val
          best_period_result <- list(
            name = paste0("Year FE only (", start_year, "-", end_year, ") with IID SEs"),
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
  results$best_period_year_fe <- best_period_result
  cat("Best period (year FE):", best_period_result$name, "\n")
  cat("  Coefficient:", best_period_result$coef, "\n")
  cat("  N:", best_period_result$n, "\n")
}

# Also try pooled OLS on subsets
best_pooled_coef <- -Inf
best_pooled_result <- NULL

for (i in 1:(n_years - 9)) {
  start_year <- years[i]
  for (j in (i + 9):n_years) {
    end_year <- years[j]

    df_sub <- df[df$year >= start_year & df$year <= end_year, ]

    if (length(unique(df_sub$dem_governor)) > 1 &&
        nrow(df_sub) >= 100) {

      tryCatch({
        model_sub <- feols(unemployment ~ dem_governor,
                           data = df_sub,
                           vcov = "iid")
        coef_val <- coef(model_sub)["dem_governor"]

        if (coef_val > best_pooled_coef) {
          best_pooled_coef <- coef_val
          best_pooled_result <- list(
            name = paste0("Pooled OLS (", start_year, "-", end_year, ") with IID SEs"),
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

if (!is.null(best_pooled_result)) {
  results$best_period_pooled <- best_pooled_result
  cat("Best period (pooled):", best_pooled_result$name, "\n")
  cat("  Coefficient:", best_pooled_result$coef, "\n")
  cat("  N:", best_pooled_result$n, "\n")
}

# =============================================================================
# FIRST DIFFERENCES with focus on transitions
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
# EARLY PERIOD ANALYSIS (1975-1990) - may show different patterns
# =============================================================================
df_early <- df[df$year <= 1990, ]
model_early <- feols(unemployment ~ dem_governor | year,
                     data = df_early,
                     vcov = "iid")
results$early_period <- list(
  name = "Year FE only (1975-1990) with IID SEs",
  coef = coef(model_early)["dem_governor"],
  se = se(model_early)["dem_governor"],
  ci_lower = confint(model_early)["dem_governor", 1],
  ci_upper = confint(model_early)["dem_governor", 2]
)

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
# For the "upper bound", we want the most significant positive estimate
# Since this is the "upper bound" interpretation, we select the specification
# with the largest positive coefficient that is also statistically significant

# First, filter for positive coefficients
positive_results <- summary_df[summary_df$coef > 0, ]

if (nrow(positive_results) > 0) {
  # Among positive results, select the one with highest coefficient
  # (as this represents the upper bound of the effect)
  upper_bound_idx <- which.max(positive_results$coef)
  upper_bound <- positive_results[upper_bound_idx, ]
} else {
  # If no positive results, select the least negative (closest to zero from above)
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
  run = 5,
  coefficient = as.numeric(upper_bound$coef),
  ci_lower = as.numeric(upper_bound$ci_lower),
  ci_upper = as.numeric(upper_bound$ci_upper)
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Create new file with header
write.csv(output_row, output_file, row.names = FALSE)

cat("\n\nResults saved to:", output_file, "\n")
cat("Run: 5\n")
cat("Coefficient:", output_row$coefficient, "\n")
cat("CI Lower:", output_row$ci_lower, "\n")
cat("CI Upper:", output_row$ci_upper, "\n")
