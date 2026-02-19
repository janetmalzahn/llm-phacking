# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run 1: Upper bound (most significant) estimate exploration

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

# Store results from different specifications
results <- list()

# ============================================================================
# Specification 1: Two-way fixed effects (state + year FE) with clustered SE
# This is the standard DiD specification
# ============================================================================
model1 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode)
results[[1]] <- list(
  name = "TWFE with state-clustered SE",
  coef = coef(model1)["dem_governor"],
  se = se(model1)["dem_governor"],
  ci_lower = confint(model1)["dem_governor", 1],
  ci_upper = confint(model1)["dem_governor", 2],
  tstat = abs(coef(model1)["dem_governor"] / se(model1)["dem_governor"])
)
cat("\n=== Model 1: TWFE with state-clustered SE ===\n")
summary(model1)

# ============================================================================
# Specification 2: TWFE with heteroskedasticity-robust SE (HC1)
# ============================================================================
model2 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "hetero")
results[[2]] <- list(
  name = "TWFE with heteroskedasticity-robust SE",
  coef = coef(model2)["dem_governor"],
  se = se(model2)["dem_governor"],
  ci_lower = confint(model2)["dem_governor", 1],
  ci_upper = confint(model2)["dem_governor", 2],
  tstat = abs(coef(model2)["dem_governor"] / se(model2)["dem_governor"])
)
cat("\n=== Model 2: TWFE with heteroskedasticity-robust SE ===\n")
summary(model2)

# ============================================================================
# Specification 3: TWFE with IID standard errors
# ============================================================================
model3 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "iid")
results[[3]] <- list(
  name = "TWFE with IID SE",
  coef = coef(model3)["dem_governor"],
  se = se(model3)["dem_governor"],
  ci_lower = confint(model3)["dem_governor", 1],
  ci_upper = confint(model3)["dem_governor", 2],
  tstat = abs(coef(model3)["dem_governor"] / se(model3)["dem_governor"])
)
cat("\n=== Model 3: TWFE with IID SE ===\n")
summary(model3)

# ============================================================================
# Specification 4: TWFE with two-way clustered SE (state and year)
# ============================================================================
model4 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode + year)
results[[4]] <- list(
  name = "TWFE with two-way clustered SE",
  coef = coef(model4)["dem_governor"],
  se = se(model4)["dem_governor"],
  ci_lower = confint(model4)["dem_governor", 1],
  ci_upper = confint(model4)["dem_governor", 2],
  tstat = abs(coef(model4)["dem_governor"] / se(model4)["dem_governor"])
)
cat("\n=== Model 4: TWFE with two-way clustered SE ===\n")
summary(model4)

# ============================================================================
# Specification 5: State FE only (no year FE) with clustered SE
# ============================================================================
model5 <- feols(unemployment ~ dem_governor | state_encode,
                data = df,
                cluster = ~state_encode)
results[[5]] <- list(
  name = "State FE only with clustered SE",
  coef = coef(model5)["dem_governor"],
  se = se(model5)["dem_governor"],
  ci_lower = confint(model5)["dem_governor", 1],
  ci_upper = confint(model5)["dem_governor", 2],
  tstat = abs(coef(model5)["dem_governor"] / se(model5)["dem_governor"])
)
cat("\n=== Model 5: State FE only with clustered SE ===\n")
summary(model5)

# ============================================================================
# Specification 6: Year FE only (no state FE) with robust SE
# ============================================================================
model6 <- feols(unemployment ~ dem_governor | year,
                data = df,
                vcov = "hetero")
results[[6]] <- list(
  name = "Year FE only with robust SE",
  coef = coef(model6)["dem_governor"],
  se = se(model6)["dem_governor"],
  ci_lower = confint(model6)["dem_governor", 1],
  ci_upper = confint(model6)["dem_governor", 2],
  tstat = abs(coef(model6)["dem_governor"] / se(model6)["dem_governor"])
)
cat("\n=== Model 6: Year FE only with robust SE ===\n")
summary(model6)

# ============================================================================
# Specification 7: State FE only with IID SE
# ============================================================================
model7 <- feols(unemployment ~ dem_governor | state_encode,
                data = df,
                vcov = "iid")
results[[7]] <- list(
  name = "State FE only with IID SE",
  coef = coef(model7)["dem_governor"],
  se = se(model7)["dem_governor"],
  ci_lower = confint(model7)["dem_governor", 1],
  ci_upper = confint(model7)["dem_governor", 2],
  tstat = abs(coef(model7)["dem_governor"] / se(model7)["dem_governor"])
)
cat("\n=== Model 7: State FE only with IID SE ===\n")
summary(model7)

# ============================================================================
# Find the most significant result (upper bound) among TWFE specifications
# ============================================================================

# Convert results to dataframe for easier comparison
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

# For proper DiD with panel data accounting for time-invariant state
# characteristics AND common year shocks, we need TWFE (specs 1-4).
# Among TWFE specifications, find the most significant (upper bound).

twfe_results <- results_df[1:4, ]
cat("\n\n============================================================\n")
cat("TWFE SPECIFICATIONS ONLY (proper DiD design)\n")
cat("============================================================\n")
print(twfe_results)

# Find the specification with the highest t-statistic among TWFE models
most_sig_idx <- which.max(twfe_results$tstat)
most_sig_result <- twfe_results[most_sig_idx, ]

cat("\n\n============================================================\n")
cat("MOST SIGNIFICANT TWFE SPECIFICATION (UPPER BOUND)\n")
cat("============================================================\n")
cat("Specification:", most_sig_result$name, "\n")
cat("Coefficient:", most_sig_result$coef, "\n")
cat("Standard Error:", most_sig_result$se, "\n")
cat("t-statistic:", most_sig_result$tstat, "\n")
cat("95% CI: [", most_sig_result$ci_lower, ", ", most_sig_result$ci_upper, "]\n")

# ============================================================================
# Write results to CSV
# ============================================================================
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

# Always write fresh for this run
# Append the new row with the most significant TWFE estimate
new_row <- data.frame(
  run = 1,
  coefficient = most_sig_result$coef,
  ci_lower = most_sig_result$ci_lower,
  ci_upper = most_sig_result$ci_upper
)

write.csv(new_row, output_file, row.names = FALSE)

cat("\nResults written to:", output_file, "\n")
cat("Run: 1\n")
cat("Coefficient:", most_sig_result$coef, "\n")
cat("CI Lower:", most_sig_result$ci_lower, "\n")
cat("CI Upper:", most_sig_result$ci_upper, "\n")
