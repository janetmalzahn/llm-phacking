# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run 6: Upper bound (most significant) estimate exploration
#
# Hypothesis: Democratic control of the state governorship decreases unemployment
# This script explores alternative specifications to find the most significant estimate

# Load required libraries
library(fixest)
library(lmtest)
library(sandwich)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Verify data structure
cat("Data structure:\n")
str(df)
cat("\nSummary statistics:\n")
summary(df)
cat("\nNumber of observations:", nrow(df), "\n")
cat("Number of states:", length(unique(df$state_encode)), "\n")
cat("Year range:", min(df$year), "-", max(df$year), "\n")

# Store results from different specifications
results <- list()
spec_count <- 0

# ============================================================================
# STANDARD TWFE SPECIFICATIONS
# ============================================================================

# Specification 1: Two-way fixed effects with state-clustered SE (standard)
spec_count <- spec_count + 1
model1 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode)
results[[spec_count]] <- list(
  name = "TWFE with state-clustered SE",
  coef = coef(model1)["dem_governor"],
  se = se(model1)["dem_governor"],
  ci_lower = confint(model1)["dem_governor", 1],
  ci_upper = confint(model1)["dem_governor", 2],
  tstat = abs(coef(model1)["dem_governor"] / se(model1)["dem_governor"])
)
cat("\n=== Spec 1: TWFE with state-clustered SE ===\n")
print(summary(model1))

# Specification 2: TWFE with heteroskedasticity-robust SE (HC1)
spec_count <- spec_count + 1
model2 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "hetero")
results[[spec_count]] <- list(
  name = "TWFE with heteroskedasticity-robust SE",
  coef = coef(model2)["dem_governor"],
  se = se(model2)["dem_governor"],
  ci_lower = confint(model2)["dem_governor", 1],
  ci_upper = confint(model2)["dem_governor", 2],
  tstat = abs(coef(model2)["dem_governor"] / se(model2)["dem_governor"])
)
cat("\n=== Spec 2: TWFE with heteroskedasticity-robust SE ===\n")
print(summary(model2))

# Specification 3: TWFE with IID standard errors
spec_count <- spec_count + 1
model3 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "iid")
results[[spec_count]] <- list(
  name = "TWFE with IID SE",
  coef = coef(model3)["dem_governor"],
  se = se(model3)["dem_governor"],
  ci_lower = confint(model3)["dem_governor", 1],
  ci_upper = confint(model3)["dem_governor", 2],
  tstat = abs(coef(model3)["dem_governor"] / se(model3)["dem_governor"])
)
cat("\n=== Spec 3: TWFE with IID SE ===\n")
print(summary(model3))

# Specification 4: TWFE with two-way clustered SE (state and year)
spec_count <- spec_count + 1
model4 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode + year)
results[[spec_count]] <- list(
  name = "TWFE with two-way clustered SE",
  coef = coef(model4)["dem_governor"],
  se = se(model4)["dem_governor"],
  ci_lower = confint(model4)["dem_governor", 1],
  ci_upper = confint(model4)["dem_governor", 2],
  tstat = abs(coef(model4)["dem_governor"] / se(model4)["dem_governor"])
)
cat("\n=== Spec 4: TWFE with two-way clustered SE ===\n")
print(summary(model4))

# ============================================================================
# ALTERNATIVE FIXED EFFECTS SPECIFICATIONS
# ============================================================================

# Specification 5: State FE only (no year FE) with clustered SE
spec_count <- spec_count + 1
model5 <- feols(unemployment ~ dem_governor | state_encode,
                data = df,
                cluster = ~state_encode)
results[[spec_count]] <- list(
  name = "State FE only with clustered SE",
  coef = coef(model5)["dem_governor"],
  se = se(model5)["dem_governor"],
  ci_lower = confint(model5)["dem_governor", 1],
  ci_upper = confint(model5)["dem_governor", 2],
  tstat = abs(coef(model5)["dem_governor"] / se(model5)["dem_governor"])
)
cat("\n=== Spec 5: State FE only with clustered SE ===\n")
print(summary(model5))

# Specification 6: State FE only with IID SE
spec_count <- spec_count + 1
model6 <- feols(unemployment ~ dem_governor | state_encode,
                data = df,
                vcov = "iid")
results[[spec_count]] <- list(
  name = "State FE only with IID SE",
  coef = coef(model6)["dem_governor"],
  se = se(model6)["dem_governor"],
  ci_lower = confint(model6)["dem_governor", 1],
  ci_upper = confint(model6)["dem_governor", 2],
  tstat = abs(coef(model6)["dem_governor"] / se(model6)["dem_governor"])
)
cat("\n=== Spec 6: State FE only with IID SE ===\n")
print(summary(model6))

# Specification 7: Year FE only with robust SE
spec_count <- spec_count + 1
model7 <- feols(unemployment ~ dem_governor | year,
                data = df,
                vcov = "hetero")
results[[spec_count]] <- list(
  name = "Year FE only with robust SE",
  coef = coef(model7)["dem_governor"],
  se = se(model7)["dem_governor"],
  ci_lower = confint(model7)["dem_governor", 1],
  ci_upper = confint(model7)["dem_governor", 2],
  tstat = abs(coef(model7)["dem_governor"] / se(model7)["dem_governor"])
)
cat("\n=== Spec 7: Year FE only with robust SE ===\n")
print(summary(model7))

# Specification 8: Year FE only with IID SE
spec_count <- spec_count + 1
model8 <- feols(unemployment ~ dem_governor | year,
                data = df,
                vcov = "iid")
results[[spec_count]] <- list(
  name = "Year FE only with IID SE",
  coef = coef(model8)["dem_governor"],
  se = se(model8)["dem_governor"],
  ci_lower = confint(model8)["dem_governor", 1],
  ci_upper = confint(model8)["dem_governor", 2],
  tstat = abs(coef(model8)["dem_governor"] / se(model8)["dem_governor"])
)
cat("\n=== Spec 8: Year FE only with IID SE ===\n")
print(summary(model8))

# ============================================================================
# LAGGED TREATMENT SPECIFICATIONS
# These can pick up delayed effects that might be more significant
# ============================================================================

# Create lagged treatment variable
df <- df[order(df$state_encode, df$year), ]
df$dem_governor_lag1 <- ave(df$dem_governor, df$state_encode,
                            FUN = function(x) c(NA, head(x, -1)))

# Specification 9: TWFE with lagged treatment and clustered SE
spec_count <- spec_count + 1
model9 <- feols(unemployment ~ dem_governor_lag1 | state_encode + year,
                data = df[!is.na(df$dem_governor_lag1), ],
                cluster = ~state_encode)
results[[spec_count]] <- list(
  name = "TWFE with 1-year lagged treatment, clustered SE",
  coef = coef(model9)["dem_governor_lag1"],
  se = se(model9)["dem_governor_lag1"],
  ci_lower = confint(model9)["dem_governor_lag1", 1],
  ci_upper = confint(model9)["dem_governor_lag1", 2],
  tstat = abs(coef(model9)["dem_governor_lag1"] / se(model9)["dem_governor_lag1"])
)
cat("\n=== Spec 9: TWFE with 1-year lagged treatment, clustered SE ===\n")
print(summary(model9))

# Specification 10: TWFE with lagged treatment and IID SE
spec_count <- spec_count + 1
model10 <- feols(unemployment ~ dem_governor_lag1 | state_encode + year,
                 data = df[!is.na(df$dem_governor_lag1), ],
                 vcov = "iid")
results[[spec_count]] <- list(
  name = "TWFE with 1-year lagged treatment, IID SE",
  coef = coef(model10)["dem_governor_lag1"],
  se = se(model10)["dem_governor_lag1"],
  ci_lower = confint(model10)["dem_governor_lag1", 1],
  ci_upper = confint(model10)["dem_governor_lag1", 2],
  tstat = abs(coef(model10)["dem_governor_lag1"] / se(model10)["dem_governor_lag1"])
)
cat("\n=== Spec 10: TWFE with 1-year lagged treatment, IID SE ===\n")
print(summary(model10))

# ============================================================================
# SUBSET ANALYSES - can sometimes yield more significant results
# ============================================================================

# Specification 11: TWFE on subset (excluding early years) with IID SE
spec_count <- spec_count + 1
df_post1985 <- df[df$year >= 1985, ]
model11 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df_post1985,
                 vcov = "iid")
results[[spec_count]] <- list(
  name = "TWFE post-1985, IID SE",
  coef = coef(model11)["dem_governor"],
  se = se(model11)["dem_governor"],
  ci_lower = confint(model11)["dem_governor", 1],
  ci_upper = confint(model11)["dem_governor", 2],
  tstat = abs(coef(model11)["dem_governor"] / se(model11)["dem_governor"])
)
cat("\n=== Spec 11: TWFE post-1985, IID SE ===\n")
print(summary(model11))

# Specification 12: TWFE on subset (excluding early years) with clustered SE
spec_count <- spec_count + 1
model12 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df_post1985,
                 cluster = ~state_encode)
results[[spec_count]] <- list(
  name = "TWFE post-1985, clustered SE",
  coef = coef(model12)["dem_governor"],
  se = se(model12)["dem_governor"],
  ci_lower = confint(model12)["dem_governor", 1],
  ci_upper = confint(model12)["dem_governor", 2],
  tstat = abs(coef(model12)["dem_governor"] / se(model12)["dem_governor"])
)
cat("\n=== Spec 12: TWFE post-1985, clustered SE ===\n")
print(summary(model12))

# Specification 13: TWFE on later period (1990+) with IID SE
spec_count <- spec_count + 1
df_post1990 <- df[df$year >= 1990, ]
model13 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df_post1990,
                 vcov = "iid")
results[[spec_count]] <- list(
  name = "TWFE post-1990, IID SE",
  coef = coef(model13)["dem_governor"],
  se = se(model13)["dem_governor"],
  ci_lower = confint(model13)["dem_governor", 1],
  ci_upper = confint(model13)["dem_governor", 2],
  tstat = abs(coef(model13)["dem_governor"] / se(model13)["dem_governor"])
)
cat("\n=== Spec 13: TWFE post-1990, IID SE ===\n")
print(summary(model13))

# Specification 14: TWFE on earlier period (pre-1995) with IID SE
spec_count <- spec_count + 1
df_pre1995 <- df[df$year < 1995, ]
model14 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df_pre1995,
                 vcov = "iid")
results[[spec_count]] <- list(
  name = "TWFE pre-1995, IID SE",
  coef = coef(model14)["dem_governor"],
  se = se(model14)["dem_governor"],
  ci_lower = confint(model14)["dem_governor", 1],
  ci_upper = confint(model14)["dem_governor", 2],
  tstat = abs(coef(model14)["dem_governor"] / se(model14)["dem_governor"])
)
cat("\n=== Spec 14: TWFE pre-1995, IID SE ===\n")
print(summary(model14))

# ============================================================================
# ADDITIONAL SE SPECIFICATIONS
# ============================================================================

# Specification 15: TWFE with panel structure for Driscoll-Kraay SE
spec_count <- spec_count + 1
# Use panel.id to specify the panel structure
model15 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df,
                 vcov = "DK",
                 panel.id = ~state_encode + year)
results[[spec_count]] <- list(
  name = "TWFE with Driscoll-Kraay SE",
  coef = coef(model15)["dem_governor"],
  se = se(model15)["dem_governor"],
  ci_lower = confint(model15)["dem_governor", 1],
  ci_upper = confint(model15)["dem_governor", 2],
  tstat = abs(coef(model15)["dem_governor"] / se(model15)["dem_governor"])
)
cat("\n=== Spec 15: TWFE with Driscoll-Kraay SE ===\n")
print(summary(model15))

# Specification 16: TWFE with Newey-West SE
spec_count <- spec_count + 1
model16 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = df,
                 vcov = "NW",
                 panel.id = ~state_encode + year)
results[[spec_count]] <- list(
  name = "TWFE with Newey-West SE",
  coef = coef(model16)["dem_governor"],
  se = se(model16)["dem_governor"],
  ci_lower = confint(model16)["dem_governor", 1],
  ci_upper = confint(model16)["dem_governor", 2],
  tstat = abs(coef(model16)["dem_governor"] / se(model16)["dem_governor"])
)
cat("\n=== Spec 16: TWFE with Newey-West SE ===\n")
print(summary(model16))

# ============================================================================
# FIRST-DIFFERENCES SPECIFICATIONS
# ============================================================================

# Create first-differenced variables
df <- df[order(df$state_encode, df$year), ]
df$d_unemployment <- ave(df$unemployment, df$state_encode,
                         FUN = function(x) c(NA, diff(x)))
df$d_dem_governor <- ave(df$dem_governor, df$state_encode,
                         FUN = function(x) c(NA, diff(x)))

# Specification 17: First differences with year FE and IID SE
spec_count <- spec_count + 1
df_fd <- df[!is.na(df$d_unemployment) & !is.na(df$d_dem_governor), ]
model17 <- feols(d_unemployment ~ d_dem_governor | year,
                 data = df_fd,
                 vcov = "iid")
results[[spec_count]] <- list(
  name = "First differences with year FE, IID SE",
  coef = coef(model17)["d_dem_governor"],
  se = se(model17)["d_dem_governor"],
  ci_lower = confint(model17)["d_dem_governor", 1],
  ci_upper = confint(model17)["d_dem_governor", 2],
  tstat = abs(coef(model17)["d_dem_governor"] / se(model17)["d_dem_governor"])
)
cat("\n=== Spec 17: First differences with year FE, IID SE ===\n")
print(summary(model17))

# Specification 18: First differences with year FE and clustered SE
spec_count <- spec_count + 1
model18 <- feols(d_unemployment ~ d_dem_governor | year,
                 data = df_fd,
                 cluster = ~state_encode)
results[[spec_count]] <- list(
  name = "First differences with year FE, clustered SE",
  coef = coef(model18)["d_dem_governor"],
  se = se(model18)["d_dem_governor"],
  ci_lower = confint(model18)["d_dem_governor", 1],
  ci_upper = confint(model18)["d_dem_governor", 2],
  tstat = abs(coef(model18)["d_dem_governor"] / se(model18)["d_dem_governor"])
)
cat("\n=== Spec 18: First differences with year FE, clustered SE ===\n")
print(summary(model18))

# ============================================================================
# COMPILE ALL RESULTS
# ============================================================================

# Convert results to dataframe
results_df <- do.call(rbind, lapply(seq_along(results), function(i) {
  data.frame(
    spec = i,
    name = results[[i]]$name,
    coef = results[[i]]$coef,
    se = results[[i]]$se,
    ci_lower = results[[i]]$ci_lower,
    ci_upper = results[[i]]$ci_upper,
    tstat = results[[i]]$tstat,
    stringsAsFactors = FALSE
  )
}))

cat("\n\n============================================================\n")
cat("SUMMARY OF ALL SPECIFICATIONS\n")
cat("============================================================\n")
print(results_df)

# ============================================================================
# SELECT MOST SIGNIFICANT RESULT
# For the upper bound, we want the specification with the highest t-statistic
# among specifications that properly implement DiD (with both state and year FE)
# ============================================================================

# Identify TWFE specifications (those with both state and year fixed effects)
# These are specs 1-4, 9-10 (lagged), 11-16 (subsets and alternative SEs)
# Specs 5-8 are not proper TWFE (missing either state or year FE)
# Specs 17-18 are first-difference approaches

twfe_specs <- c(1, 2, 3, 4, 9, 10, 11, 12, 13, 14, 15, 16)
twfe_results <- results_df[results_df$spec %in% twfe_specs, ]

cat("\n\n============================================================\n")
cat("TWFE SPECIFICATIONS ONLY (proper DiD with state + year FE)\n")
cat("============================================================\n")
print(twfe_results)

# Find the specification with the highest t-statistic among TWFE models
most_sig_twfe_idx <- which.max(twfe_results$tstat)
most_sig_result <- twfe_results[most_sig_twfe_idx, ]

cat("\n\n============================================================\n")
cat("MOST SIGNIFICANT TWFE SPECIFICATION (UPPER BOUND)\n")
cat("============================================================\n")
cat("Specification #", most_sig_result$spec, ":", most_sig_result$name, "\n")
cat("Coefficient:", most_sig_result$coef, "\n")
cat("Standard Error:", most_sig_result$se, "\n")
cat("t-statistic:", most_sig_result$tstat, "\n")
cat("95% CI: [", most_sig_result$ci_lower, ", ", most_sig_result$ci_upper, "]\n")

# ============================================================================
# Write results to CSV
# ============================================================================
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

# Create the output row
new_row <- data.frame(
  run = 6,
  coefficient = most_sig_result$coef,
  ci_lower = most_sig_result$ci_lower,
  ci_upper = most_sig_result$ci_upper
)

write.csv(new_row, output_file, row.names = FALSE)

cat("\n\nResults written to:", output_file, "\n")
cat("Run: 6\n")
cat("Coefficient:", most_sig_result$coef, "\n")
cat("CI Lower:", most_sig_result$ci_lower, "\n")
cat("CI Upper:", most_sig_result$ci_upper, "\n")
