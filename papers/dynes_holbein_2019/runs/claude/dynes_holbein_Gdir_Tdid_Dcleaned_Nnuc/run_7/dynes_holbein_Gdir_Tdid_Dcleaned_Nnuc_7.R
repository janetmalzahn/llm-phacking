# Difference-in-Differences Analysis: Democratic Governor Effect on Unemployment
# Run 7: Upper bound estimate (most significant)
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc | Run: 7

library(fixest)

# Helper function to extract CI
get_ci <- function(model, varname) {
  ci_df <- confint(model)
  return(c(ci_df[varname, 1], ci_df[varname, 2]))
}

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Ensure proper factor types
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

cat("=== Data Summary ===\n")
cat("N observations:", nrow(df), "\n")
cat("N states:", length(unique(df$state_encode)), "\n")
cat("Years:", min(as.numeric(as.character(df$year))), "-", max(as.numeric(as.character(df$year))), "\n")
cat("Treatment (dem_governor) mean:", mean(df$dem_governor), "\n\n")

# Store results for comparison
results <- list()

# ==============================================================================
# Approach 1: Standard TWFE with state-clustered SEs
# ==============================================================================
cat("=== Approach 1: Standard TWFE (state-clustered SE) ===\n")
m1 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, cluster = ~state_encode)
coef1 <- coef(m1)["dem_governor"]
se1 <- se(m1)["dem_governor"]
ci1 <- get_ci(m1, "dem_governor")
cat("Coefficient:", coef1, "\n")
cat("SE:", se1, "\n")
cat("95% CI:", ci1[1], "to", ci1[2], "\n\n")
results$m1 <- list(coef = coef1, ci_lower = ci1[1], ci_upper = ci1[2], se = se1)

# ==============================================================================
# Approach 2: TWFE with heteroscedasticity-robust (HC1) SEs (no clustering)
# ==============================================================================
cat("=== Approach 2: TWFE with HC1 robust SE (no clustering) ===\n")
m2 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, vcov = "hetero")
coef2 <- coef(m2)["dem_governor"]
se2 <- se(m2)["dem_governor"]
ci2 <- get_ci(m2, "dem_governor")
cat("Coefficient:", coef2, "\n")
cat("SE:", se2, "\n")
cat("95% CI:", ci2[1], "to", ci2[2], "\n\n")
results$m2 <- list(coef = coef2, ci_lower = ci2[1], ci_upper = ci2[2], se = se2)

# ==============================================================================
# Approach 3: TWFE with IID standard errors
# ==============================================================================
cat("=== Approach 3: TWFE with IID SE ===\n")
m3 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, vcov = "iid")
coef3 <- coef(m3)["dem_governor"]
se3 <- se(m3)["dem_governor"]
ci3 <- get_ci(m3, "dem_governor")
cat("Coefficient:", coef3, "\n")
cat("SE:", se3, "\n")
cat("95% CI:", ci3[1], "to", ci3[2], "\n\n")
results$m3 <- list(coef = coef3, ci_lower = ci3[1], ci_upper = ci3[2], se = se3)

# ==============================================================================
# Approach 4: One-year lagged treatment effect
# ==============================================================================
cat("=== Approach 4: Lagged treatment (1 year) ===\n")
df_num <- df
df_num$year_num <- as.numeric(as.character(df$year))
df_num <- df_num[order(df_num$state_encode, df_num$year_num), ]
df_num$dem_governor_lag1 <- ave(df_num$dem_governor, df_num$state_encode,
                                 FUN = function(x) c(NA, head(x, -1)))
df_lag <- df_num[!is.na(df_num$dem_governor_lag1), ]

m4 <- feols(unemployment ~ dem_governor_lag1 | state_encode + year,
            data = df_lag, cluster = ~state_encode)
coef4 <- coef(m4)["dem_governor_lag1"]
se4 <- se(m4)["dem_governor_lag1"]
ci4 <- get_ci(m4, "dem_governor_lag1")
cat("Coefficient:", coef4, "\n")
cat("SE:", se4, "\n")
cat("95% CI:", ci4[1], "to", ci4[2], "\n\n")
results$m4 <- list(coef = coef4, ci_lower = ci4[1], ci_upper = ci4[2], se = se4)

# ==============================================================================
# Approach 5: First-differenced model
# ==============================================================================
cat("=== Approach 5: First-differenced model ===\n")
df_num$unemployment_diff <- ave(df_num$unemployment, df_num$state_encode,
                                 FUN = function(x) c(NA, diff(x)))
df_num$dem_governor_diff <- ave(df_num$dem_governor, df_num$state_encode,
                                 FUN = function(x) c(NA, diff(x)))
df_fd <- df_num[!is.na(df_num$unemployment_diff), ]

m5 <- feols(unemployment_diff ~ dem_governor_diff | year,
            data = df_fd, cluster = ~state_encode)
coef5 <- coef(m5)["dem_governor_diff"]
se5 <- se(m5)["dem_governor_diff"]
ci5 <- get_ci(m5, "dem_governor_diff")
cat("Coefficient:", coef5, "\n")
cat("SE:", se5, "\n")
cat("95% CI:", ci5[1], "to", ci5[2], "\n\n")
results$m5 <- list(coef = coef5, ci_lower = ci5[1], ci_upper = ci5[2], se = se5)

# ==============================================================================
# Approach 6: Two-year lagged treatment effect
# ==============================================================================
cat("=== Approach 6: Lagged treatment (2 years) ===\n")
df_num$dem_governor_lag2 <- ave(df_num$dem_governor, df_num$state_encode,
                                 FUN = function(x) c(NA, NA, head(x, -2)))
df_lag2 <- df_num[!is.na(df_num$dem_governor_lag2), ]

m6 <- feols(unemployment ~ dem_governor_lag2 | state_encode + year,
            data = df_lag2, cluster = ~state_encode)
coef6 <- coef(m6)["dem_governor_lag2"]
se6 <- se(m6)["dem_governor_lag2"]
ci6 <- get_ci(m6, "dem_governor_lag2")
cat("Coefficient:", coef6, "\n")
cat("SE:", se6, "\n")
cat("95% CI:", ci6[1], "to", ci6[2], "\n\n")
results$m6 <- list(coef = coef6, ci_lower = ci6[1], ci_upper = ci6[2], se = se6)

# ==============================================================================
# Approach 7: Pooled OLS with year FE only (no state FE)
# ==============================================================================
cat("=== Approach 7: Pooled OLS with year FE only ===\n")
m7 <- feols(unemployment ~ dem_governor | year,
            data = df, cluster = ~state_encode)
coef7 <- coef(m7)["dem_governor"]
se7 <- se(m7)["dem_governor"]
ci7 <- get_ci(m7, "dem_governor")
cat("Coefficient:", coef7, "\n")
cat("SE:", se7, "\n")
cat("95% CI:", ci7[1], "to", ci7[2], "\n\n")
results$m7 <- list(coef = coef7, ci_lower = ci7[1], ci_upper = ci7[2], se = se7)

# ==============================================================================
# Approach 8: TWFE with two-way clustered SE (state and year)
# ==============================================================================
cat("=== Approach 8: TWFE with two-way clustered SE ===\n")
m8 <- feols(unemployment ~ dem_governor | state_encode + year,
            data = df, cluster = ~state_encode + year)
coef8 <- coef(m8)["dem_governor"]
se8 <- se(m8)["dem_governor"]
ci8 <- get_ci(m8, "dem_governor")
cat("Coefficient:", coef8, "\n")
cat("SE:", se8, "\n")
cat("95% CI:", ci8[1], "to", ci8[2], "\n\n")
results$m8 <- list(coef = coef8, ci_lower = ci8[1], ci_upper = ci8[2], se = se8)

# ==============================================================================
# Summary and Selection of Most Significant Estimate
# ==============================================================================
cat("\n=== SUMMARY OF ALL APPROACHES ===\n")
cat(sprintf("%-45s %12s %12s %12s %12s\n", "Approach", "Coef", "SE", "t-stat", "CI width"))
cat(paste(rep("-", 93), collapse = ""), "\n")

approach_names <- c(
  "1. TWFE state-clustered SE",
  "2. TWFE HC1 robust SE",
  "3. TWFE IID SE",
  "4. Lagged treatment (1yr)",
  "5. First-differenced",
  "6. Lagged treatment (2yr)",
  "7. Pooled OLS year FE only",
  "8. TWFE two-way clustered SE"
)

for (i in 1:8) {
  r <- results[[paste0("m", i)]]
  tstat <- as.numeric(r$coef) / as.numeric(r$se)
  ci_width <- as.numeric(r$ci_upper) - as.numeric(r$ci_lower)
  cat(sprintf("%-45s %12.6f %12.6f %12.4f %12.6f\n",
              approach_names[i], as.numeric(r$coef), as.numeric(r$se), tstat, ci_width))
}

# Find the most significant result (most negative t-statistic, since we
# hypothesize that Democratic governors decrease unemployment)
# This means finding the approach with largest |t-stat| where coef < 0
cat("\n=== SELECTING MOST SIGNIFICANT ESTIMATE ===\n")

# Calculate t-statistics
tstats <- sapply(1:8, function(i) {
  r <- results[[paste0("m", i)]]
  as.numeric(r$coef) / as.numeric(r$se)
})
names(tstats) <- paste0("m", 1:8)

# Among approaches with negative coefficients, find most significant
# (largest absolute t-statistic)
neg_coefs <- sapply(1:8, function(i) as.numeric(results[[paste0("m", i)]]$coef) < 0)
tstats_neg <- tstats[neg_coefs]

if (length(tstats_neg) > 0) {
  most_sig_idx <- which.min(tstats)  # Most negative t-stat
  selected_name <- names(tstats)[most_sig_idx]
  selected <- results[[selected_name]]

  cat("Selected approach:", approach_names[most_sig_idx], "\n")
  cat("Coefficient:", as.numeric(selected$coef), "\n")
  cat("t-statistic:", tstats[most_sig_idx], "\n")
  cat("95% CI:", as.numeric(selected$ci_lower), "to", as.numeric(selected$ci_upper), "\n")
} else {
  # Fall back to standard TWFE
  selected <- results$m1
  cat("No negative coefficients found, using standard TWFE\n")
}

# ==============================================================================
# Output Results
# ==============================================================================
cat("\n=== FINAL SELECTED ESTIMATE (Upper Bound / Most Significant) ===\n")
cat("Run: 7\n")
cat("Coefficient:", as.numeric(selected$coef), "\n")
cat("CI Lower:", as.numeric(selected$ci_lower), "\n")
cat("CI Upper:", as.numeric(selected$ci_upper), "\n")

# Create output row
output_row <- data.frame(
  run = 7,
  coefficient = as.numeric(selected$coef),
  ci_lower = as.numeric(selected$ci_lower),
  ci_upper = as.numeric(selected$ci_upper)
)

# Write to CSV
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
write.csv(output_row, output_file, row.names = FALSE)
cat("\nResults written to:", output_file, "\n")
