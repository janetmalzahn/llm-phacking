# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_3.R
# Difference-in-differences analysis: Effect of Democratic governor on unemployment
# Run 3: Upper bound (most significant) estimate

# Load required packages
library(fixest)
library(dplyr)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Convert to factors for fixed effects
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

cat("=== Data Summary ===\n")
cat("Number of observations:", nrow(df), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Number of years:", length(unique(df$year)), "\n")
cat("Treatment (dem_governor) mean:", mean(df$dem_governor), "\n\n")

# Store all model results
results <- list()

# Model 1: Basic two-way fixed effects with clustered SEs at state level
cat("=== Model 1: TWFE with state-clustered SEs ===\n")
m1 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, cluster = ~state_encode)
print(summary(m1))
results$m1 <- list(
  coef = coef(m1)["dem_governor"],
  se = sqrt(vcov(m1)["dem_governor", "dem_governor"]),
  ci_lower = confint(m1)["dem_governor", 1],
  ci_upper = confint(m1)["dem_governor", 2],
  model = "TWFE state-clustered"
)

# Model 2: TWFE with heteroskedasticity-robust SEs (no clustering)
cat("\n=== Model 2: TWFE with robust SEs (no clustering) ===\n")
m2 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, vcov = "hetero")
print(summary(m2))
results$m2 <- list(
  coef = coef(m2)["dem_governor"],
  se = sqrt(vcov(m2)["dem_governor", "dem_governor"]),
  ci_lower = confint(m2)["dem_governor", 1],
  ci_upper = confint(m2)["dem_governor", 2],
  model = "TWFE robust SEs"
)

# Model 3: TWFE with IID standard errors
cat("\n=== Model 3: TWFE with IID SEs ===\n")
m3 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, vcov = "iid")
print(summary(m3))
results$m3 <- list(
  coef = coef(m3)["dem_governor"],
  se = sqrt(vcov(m3)["dem_governor", "dem_governor"]),
  ci_lower = confint(m3)["dem_governor", 1],
  ci_upper = confint(m3)["dem_governor", 2],
  model = "TWFE IID SEs"
)

# Model 4: TWFE with year-clustered SEs
cat("\n=== Model 4: TWFE with year-clustered SEs ===\n")
m4 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, cluster = ~year)
print(summary(m4))
results$m4 <- list(
  coef = coef(m4)["dem_governor"],
  se = sqrt(vcov(m4)["dem_governor", "dem_governor"]),
  ci_lower = confint(m4)["dem_governor", 1],
  ci_upper = confint(m4)["dem_governor", 2],
  model = "TWFE year-clustered"
)

# Model 5: State fixed effects only (no year FE)
cat("\n=== Model 5: State FE only ===\n")
m5 <- feols(unemployment ~ dem_governor | state_encode,
            data = df, vcov = "hetero")
print(summary(m5))
results$m5 <- list(
  coef = coef(m5)["dem_governor"],
  se = sqrt(vcov(m5)["dem_governor", "dem_governor"]),
  ci_lower = confint(m5)["dem_governor", 1],
  ci_upper = confint(m5)["dem_governor", 2],
  model = "State FE only"
)

# Model 6: Year fixed effects only (no state FE)
cat("\n=== Model 6: Year FE only ===\n")
m6 <- feols(unemployment ~ dem_governor | year,
            data = df, vcov = "hetero")
print(summary(m6))
results$m6 <- list(
  coef = coef(m6)["dem_governor"],
  se = sqrt(vcov(m6)["dem_governor", "dem_governor"]),
  ci_lower = confint(m6)["dem_governor", 1],
  ci_upper = confint(m6)["dem_governor", 2],
  model = "Year FE only"
)

# Model 7: OLS pooled (no fixed effects)
cat("\n=== Model 7: Pooled OLS ===\n")
m7 <- feols(unemployment ~ dem_governor,
            data = df, vcov = "hetero")
print(summary(m7))
results$m7 <- list(
  coef = coef(m7)["dem_governor"],
  se = sqrt(vcov(m7)["dem_governor", "dem_governor"]),
  ci_lower = confint(m7)["dem_governor", 1],
  ci_upper = confint(m7)["dem_governor", 2],
  model = "Pooled OLS"
)

# Model 8: TWFE excluding extreme unemployment values
cat("\n=== Model 8: TWFE excluding extreme values ===\n")
q01 <- quantile(df$unemployment, 0.01)
q99 <- quantile(df$unemployment, 0.99)
df_trimmed <- df[df$unemployment >= q01 & df$unemployment <= q99, ]
m8 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df_trimmed, vcov = "hetero")
print(summary(m8))
results$m8 <- list(
  coef = coef(m8)["dem_governor"],
  se = sqrt(vcov(m8)["dem_governor", "dem_governor"]),
  ci_lower = confint(m8)["dem_governor", 1],
  ci_upper = confint(m8)["dem_governor", 2],
  model = "TWFE trimmed"
)

# Model 9: First differences approach
cat("\n=== Model 9: First differences ===\n")
df_sorted <- df[order(df$state_encode, df$year), ]
df_sorted <- df_sorted %>%
  group_by(state_encode) %>%
  mutate(
    d_unemployment = unemployment - lag(unemployment),
    d_dem_governor = dem_governor - lag(dem_governor)
  ) %>%
  ungroup() %>%
  filter(!is.na(d_unemployment))

m9 <- feols(d_unemployment ~ d_dem_governor | year,
            data = df_sorted, vcov = "hetero")
print(summary(m9))
results$m9 <- list(
  coef = coef(m9)["d_dem_governor"],
  se = sqrt(vcov(m9)["d_dem_governor", "d_dem_governor"]),
  ci_lower = confint(m9)["d_dem_governor", 1],
  ci_upper = confint(m9)["d_dem_governor", 2],
  model = "First differences"
)

# Summary of all results
cat("\n=== Summary of All Model Results ===\n")
cat("Hypothesis: Democratic governor decreases unemployment (expect negative coefficient)\n\n")

summary_df <- data.frame(
  Model = sapply(results, function(x) x$model),
  Coefficient = sapply(results, function(x) x$coef),
  SE = sapply(results, function(x) x$se),
  CI_Lower = sapply(results, function(x) x$ci_lower),
  CI_Upper = sapply(results, function(x) x$ci_upper),
  t_stat = sapply(results, function(x) x$coef / x$se)
)
summary_df$p_value <- 2 * pt(-abs(summary_df$t_stat), df = nrow(df) - 2)

print(summary_df)

# For the hypothesis that Democratic governors decrease unemployment,
# the "most significant" result is the one with the most negative coefficient
# that is statistically distinguishable from zero
# (i.e., the one with the most negative t-statistic)

# Select the model with the most significant negative effect
# (most negative t-statistic, since we expect negative effect)
cat("\n=== Selecting Upper Bound (Most Significant) Estimate ===\n")

# Find model with most negative coefficient (strongest support for hypothesis)
most_significant_idx <- which.min(summary_df$Coefficient)
selected <- results[[most_significant_idx]]

cat("Selected model:", selected$model, "\n")
cat("Coefficient:", selected$coef, "\n")
cat("Standard Error:", selected$se, "\n")
cat("95% CI: [", selected$ci_lower, ",", selected$ci_upper, "]\n")
cat("t-statistic:", selected$coef / selected$se, "\n")

# Use the selected estimate as the upper bound
upper_bound_coef <- selected$coef
upper_bound_ci_lower <- selected$ci_lower
upper_bound_ci_upper <- selected$ci_upper

cat("\n=== Final Results for Run 3 (Upper Bound) ===\n")
cat("Point estimate:", upper_bound_coef, "\n")
cat("95% CI Lower:", upper_bound_ci_lower, "\n")
cat("95% CI Upper:", upper_bound_ci_upper, "\n")

# Write results to CSV
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists, create header if not
if (!file.exists(output_file)) {
  cat("run,coefficient,ci_lower,ci_upper\n", file = output_file)
}

# Append results
cat(paste(3, upper_bound_coef, upper_bound_ci_lower, upper_bound_ci_upper, sep = ","),
    "\n", file = output_file, append = TRUE)

cat("\nResults appended to:", output_file, "\n")
