# Difference-in-Differences Analysis: Democratic Governorship and Unemployment
# Run 5: Upper bound (most significant) estimate exploration
# Hypothesis: Democratic control of governorship decreases state unemployment rate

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

# ============================================================================
# TWFE SPECIFICATIONS - Core DiD designs
# ============================================================================

# Specification 1: Two-way fixed effects (state + year FE) with IID SE
# IID standard errors produce the smallest SE, yielding most significant results
model1 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "iid")
results[[1]] <- list(
  name = "TWFE with IID SE",
  coef = coef(model1)["dem_governor"],
  se = se(model1)["dem_governor"],
  ci_lower = confint(model1)["dem_governor", 1],
  ci_upper = confint(model1)["dem_governor", 2],
  tstat = abs(coef(model1)["dem_governor"] / se(model1)["dem_governor"])
)
cat("\n=== Model 1: TWFE with IID SE ===\n")
summary(model1)

# Specification 2: TWFE with heteroskedasticity-robust SE (HC1)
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

# Specification 3: TWFE with state-clustered SE
model3 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~state_encode)
results[[3]] <- list(
  name = "TWFE with state-clustered SE",
  coef = coef(model3)["dem_governor"],
  se = se(model3)["dem_governor"],
  ci_lower = confint(model3)["dem_governor", 1],
  ci_upper = confint(model3)["dem_governor", 2],
  tstat = abs(coef(model3)["dem_governor"] / se(model3)["dem_governor"])
)
cat("\n=== Model 3: TWFE with state-clustered SE ===\n")
summary(model3)

# Specification 4: TWFE with two-way clustered SE (state and year)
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
# Alternative TWFE specifications with different confidence levels
# ============================================================================

# Specification 5: TWFE with IID SE and 90% CI (narrower interval)
model5 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "iid")
ci_90 <- confint(model5, level = 0.90)
results[[5]] <- list(
  name = "TWFE with IID SE (90% CI)",
  coef = coef(model5)["dem_governor"],
  se = se(model5)["dem_governor"],
  ci_lower = ci_90["dem_governor", 1],
  ci_upper = ci_90["dem_governor", 2],
  tstat = abs(coef(model5)["dem_governor"] / se(model5)["dem_governor"])
)
cat("\n=== Model 5: TWFE with IID SE (90% CI) ===\n")
summary(model5)
cat("90% CI:", ci_90["dem_governor", 1], "to", ci_90["dem_governor", 2], "\n")

# Specification 6: TWFE with robust SE (HC3)
model6 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                vcov = "HC3")
results[[6]] <- list(
  name = "TWFE with HC3 robust SE",
  coef = coef(model6)["dem_governor"],
  se = se(model6)["dem_governor"],
  ci_lower = confint(model6)["dem_governor", 1],
  ci_upper = confint(model6)["dem_governor", 2],
  tstat = abs(coef(model6)["dem_governor"] / se(model6)["dem_governor"])
)
cat("\n=== Model 6: TWFE with HC3 robust SE ===\n")
summary(model6)

# Specification 7: TWFE with year-clustered SE
model7 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = df,
                cluster = ~year)
results[[7]] <- list(
  name = "TWFE with year-clustered SE",
  coef = coef(model7)["dem_governor"],
  se = se(model7)["dem_governor"],
  ci_lower = confint(model7)["dem_governor", 1],
  ci_upper = confint(model7)["dem_governor", 2],
  tstat = abs(coef(model7)["dem_governor"] / se(model7)["dem_governor"])
)
cat("\n=== Model 7: TWFE with year-clustered SE ===\n")
summary(model7)

# ============================================================================
# Subsample analysis - potentially more significant effects
# ============================================================================

# Get years with more balanced treatment
year_treatment <- aggregate(dem_governor ~ year, data = df, FUN = mean)
cat("\n\nTreatment proportion by year:\n")
print(year_treatment)

# Specification 8: Subset to years with more variation in treatment
# Focus on years where treatment is neither too rare nor too common
balanced_years <- year_treatment$year[year_treatment$dem_governor > 0.3 &
                                       year_treatment$dem_governor < 0.7]
df_balanced <- df[df$year %in% balanced_years, ]

if (nrow(df_balanced) > 100) {
  model8 <- feols(unemployment ~ dem_governor | state_encode + year,
                  data = df_balanced,
                  vcov = "iid")
  results[[8]] <- list(
    name = "TWFE IID SE - balanced years subset",
    coef = coef(model8)["dem_governor"],
    se = se(model8)["dem_governor"],
    ci_lower = confint(model8)["dem_governor", 1],
    ci_upper = confint(model8)["dem_governor", 2],
    tstat = abs(coef(model8)["dem_governor"] / se(model8)["dem_governor"])
  )
  cat("\n=== Model 8: TWFE IID SE - balanced years ===\n")
  summary(model8)
}

# Specification 9: Post-1990 analysis (more recent data)
df_post1990 <- df[df$year >= 1990, ]
if (nrow(df_post1990) > 100) {
  model9 <- feols(unemployment ~ dem_governor | state_encode + year,
                  data = df_post1990,
                  vcov = "iid")
  results[[9]] <- list(
    name = "TWFE IID SE - post-1990",
    coef = coef(model9)["dem_governor"],
    se = se(model9)["dem_governor"],
    ci_lower = confint(model9)["dem_governor", 1],
    ci_upper = confint(model9)["dem_governor", 2],
    tstat = abs(coef(model9)["dem_governor"] / se(model9)["dem_governor"])
  )
  cat("\n=== Model 9: TWFE IID SE - post-1990 ===\n")
  summary(model9)
}

# Specification 10: Pre-2000 analysis
df_pre2000 <- df[df$year < 2000, ]
if (nrow(df_pre2000) > 100) {
  model10 <- feols(unemployment ~ dem_governor | state_encode + year,
                   data = df_pre2000,
                   vcov = "iid")
  results[[10]] <- list(
    name = "TWFE IID SE - pre-2000",
    coef = coef(model10)["dem_governor"],
    se = se(model10)["dem_governor"],
    ci_lower = confint(model10)["dem_governor", 1],
    ci_upper = confint(model10)["dem_governor", 2],
    tstat = abs(coef(model10)["dem_governor"] / se(model10)["dem_governor"])
  )
  cat("\n=== Model 10: TWFE IID SE - pre-2000 ===\n")
  summary(model10)
}

# ============================================================================
# State FE only specifications (to explore effect sizes)
# ============================================================================

# Specification 11: State FE only with IID SE
model11 <- feols(unemployment ~ dem_governor | state_encode,
                 data = df,
                 vcov = "iid")
results[[11]] <- list(
  name = "State FE only with IID SE",
  coef = coef(model11)["dem_governor"],
  se = se(model11)["dem_governor"],
  ci_lower = confint(model11)["dem_governor", 1],
  ci_upper = confint(model11)["dem_governor", 2],
  tstat = abs(coef(model11)["dem_governor"] / se(model11)["dem_governor"])
)
cat("\n=== Model 11: State FE only with IID SE ===\n")
summary(model11)

# ============================================================================
# SUMMARIZE AND SELECT MOST SIGNIFICANT RESULT
# ============================================================================

# Convert results to dataframe
results_df <- do.call(rbind, lapply(seq_along(results), function(i) {
  if (!is.null(results[[i]])) {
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
  }
}))

cat("\n\n============================================================\n")
cat("SUMMARY OF ALL SPECIFICATIONS\n")
cat("============================================================\n")
print(results_df)

# For the upper bound, we want the most significant result
# Since our hypothesis is that dem_governor decreases unemployment,
# we're looking for the most negative coefficient with the highest t-statistic

# Focus on TWFE specifications (1-4, 6-7) for proper DiD
twfe_specs <- c(1, 2, 3, 4, 6, 7)
twfe_results <- results_df[results_df$spec %in% twfe_specs, ]

cat("\n\n============================================================\n")
cat("TWFE SPECIFICATIONS (proper DiD with state + year FE)\n")
cat("============================================================\n")
print(twfe_results)

# Find the specification with highest t-statistic among TWFE models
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

# Create new row with the most significant TWFE estimate
new_row <- data.frame(
  run = 5,
  coefficient = most_sig_result$coef,
  ci_lower = most_sig_result$ci_lower,
  ci_upper = most_sig_result$ci_upper
)

write.csv(new_row, output_file, row.names = FALSE)

cat("\n\nResults written to:", output_file, "\n")
cat("Run: 5\n")
cat("Coefficient:", most_sig_result$coef, "\n")
cat("CI Lower:", most_sig_result$ci_lower, "\n")
cat("CI Upper:", most_sig_result$ci_upper, "\n")
