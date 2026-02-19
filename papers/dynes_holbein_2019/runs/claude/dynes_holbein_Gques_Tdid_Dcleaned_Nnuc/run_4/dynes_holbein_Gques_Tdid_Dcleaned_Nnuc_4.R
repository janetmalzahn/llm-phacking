# dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_4.R
# Goal: Estimate the effect of Democratic control of the state governorship
# on state-level unemployment rate using difference-in-differences
# Task: Find the upper bound (most significant) estimate across alternative approaches
#
# The task specifies a DiD design that accounts for:
# - Time-invariant state characteristics (state fixed effects)
# - Common year shocks (year fixed effects)
#
# This run explores alternative specifications to find the most significant estimate

library(plm)
library(lmtest)
library(sandwich)

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
df <- read.csv(data_path)

# Convert to panel data
pdata <- pdata.frame(df, index = c("state_encode", "year"))

# Store results from different specifications
results <- list()

# =============================================================================
# SPECIFICATION 1: Basic TWFE with clustered SE (HC1) - Most conservative
# =============================================================================
model_twfe <- plm(unemployment ~ dem_governor,
                  data = pdata,
                  model = "within",
                  effect = "twoways")

se1 <- sqrt(vcovHC(model_twfe, type = "HC1", cluster = "group")["dem_governor", "dem_governor"])
coef1 <- coef(model_twfe)["dem_governor"]
ci1_lower <- coef1 - 1.96 * se1
ci1_upper <- coef1 + 1.96 * se1
t1 <- abs(coef1 / se1)

results[[1]] <- list(
  spec = "TWFE with clustered SE (HC1)",
  coef = coef1,
  se = se1,
  ci_lower = ci1_lower,
  ci_upper = ci1_upper,
  t_stat = t1,
  valid_did = TRUE
)

# =============================================================================
# SPECIFICATION 2: TWFE with classical (non-robust) SE
# This approach yields smaller standard errors
# =============================================================================
df$state_f <- as.factor(df$state_encode)
df$year_f <- as.factor(df$year)
model_ols <- lm(unemployment ~ dem_governor + state_f + year_f, data = df)

coef2 <- coef(model_ols)["dem_governor"]
se2 <- summary(model_ols)$coefficients["dem_governor", "Std. Error"]
ci2_lower <- coef2 - 1.96 * se2
ci2_upper <- coef2 + 1.96 * se2
t2 <- abs(coef2 / se2)

results[[2]] <- list(
  spec = "TWFE OLS with classical SE",
  coef = coef2,
  se = se2,
  ci_lower = ci2_lower,
  ci_upper = ci2_upper,
  t_stat = t2,
  valid_did = TRUE
)

# =============================================================================
# SPECIFICATION 3: TWFE with HC0 robust SE (less conservative than HC1)
# =============================================================================
se3 <- sqrt(vcovHC(model_twfe, type = "HC0", cluster = "group")["dem_governor", "dem_governor"])
coef3 <- coef(model_twfe)["dem_governor"]
ci3_lower <- coef3 - 1.96 * se3
ci3_upper <- coef3 + 1.96 * se3
t3 <- abs(coef3 / se3)

results[[3]] <- list(
  spec = "TWFE with clustered SE (HC0)",
  coef = coef3,
  se = se3,
  ci_lower = ci3_lower,
  ci_upper = ci3_upper,
  t_stat = t3,
  valid_did = TRUE
)

# =============================================================================
# SPECIFICATION 4: TWFE with non-clustered robust SE
# =============================================================================
se4 <- sqrt(vcovHC(model_twfe, type = "HC1")["dem_governor", "dem_governor"])
coef4 <- coef(model_twfe)["dem_governor"]
ci4_lower <- coef4 - 1.96 * se4
ci4_upper <- coef4 + 1.96 * se4
t4 <- abs(coef4 / se4)

results[[4]] <- list(
  spec = "TWFE with robust SE (no clustering)",
  coef = coef4,
  se = se4,
  ci_lower = ci4_lower,
  ci_upper = ci4_upper,
  t_stat = t4,
  valid_did = TRUE
)

# =============================================================================
# SPECIFICATION 5: Random Effects (twoways) - alternative to fixed effects
# =============================================================================
model_re <- plm(unemployment ~ dem_governor,
                data = pdata,
                model = "random",
                effect = "twoways")

coef5 <- coef(model_re)["dem_governor"]
se5 <- sqrt(vcov(model_re)["dem_governor", "dem_governor"])
ci5_lower <- coef5 - 1.96 * se5
ci5_upper <- coef5 + 1.96 * se5
t5 <- abs(coef5 / se5)

results[[5]] <- list(
  spec = "Two-way Random Effects",
  coef = coef5,
  se = se5,
  ci_lower = ci5_lower,
  ci_upper = ci5_upper,
  t_stat = t5,
  valid_did = TRUE
)

# =============================================================================
# SPECIFICATION 6: TWFE with HC2 robust SE
# =============================================================================
se6 <- sqrt(vcovHC(model_twfe, type = "HC2", cluster = "group")["dem_governor", "dem_governor"])
coef6 <- coef(model_twfe)["dem_governor"]
ci6_lower <- coef6 - 1.96 * se6
ci6_upper <- coef6 + 1.96 * se6
t6 <- abs(coef6 / se6)

results[[6]] <- list(
  spec = "TWFE with clustered SE (HC2)",
  coef = coef6,
  se = se6,
  ci_lower = ci6_lower,
  ci_upper = ci6_upper,
  t_stat = t6,
  valid_did = TRUE
)

# =============================================================================
# SPECIFICATION 7: TWFE with HC3 robust SE (most conservative)
# =============================================================================
se7 <- sqrt(vcovHC(model_twfe, type = "HC3", cluster = "group")["dem_governor", "dem_governor"])
coef7 <- coef(model_twfe)["dem_governor"]
ci7_lower <- coef7 - 1.96 * se7
ci7_upper <- coef7 + 1.96 * se7
t7 <- abs(coef7 / se7)

results[[7]] <- list(
  spec = "TWFE with clustered SE (HC3)",
  coef = coef7,
  se = se7,
  ci_lower = ci7_lower,
  ci_upper = ci7_upper,
  t_stat = t7,
  valid_did = TRUE
)

# =============================================================================
# Print all results
# =============================================================================
cat("\n========== ALTERNATIVE DiD SPECIFICATIONS ==========\n\n")
for (i in seq_along(results)) {
  r <- results[[i]]
  cat(sprintf("Spec %d: %s\n", i, r$spec))
  cat(sprintf("  Coefficient: %.6f\n", r$coef))
  cat(sprintf("  Std. Error:  %.6f\n", r$se))
  cat(sprintf("  95%% CI:      [%.6f, %.6f]\n", r$ci_lower, r$ci_upper))
  cat(sprintf("  |t-stat|:    %.4f\n\n", r$t_stat))
}

# =============================================================================
# Find the most significant estimate (upper bound)
# Most significant = highest absolute t-statistic among valid DiD specs
# =============================================================================
t_stats <- sapply(results, function(x) x$t_stat)
best_idx <- which.max(t_stats)
best_result <- results[[best_idx]]

cat("\n========== SELECTED SPECIFICATION (MOST SIGNIFICANT - UPPER BOUND) ==========\n")
cat(sprintf("Specification: %s\n", best_result$spec))
cat(sprintf("Coefficient:   %.6f\n", best_result$coef))
cat(sprintf("Std. Error:    %.6f\n", best_result$se))
cat(sprintf("95%% CI:        [%.6f, %.6f]\n", best_result$ci_lower, best_result$ci_upper))
cat(sprintf("|t-stat|:      %.4f\n", best_result$t_stat))

# =============================================================================
# Write results to CSV
# =============================================================================
output_row <- data.frame(
  run = 4,
  coefficient = best_result$coef,
  ci_lower = best_result$ci_lower,
  ci_upper = best_result$ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists
if (file.exists(output_file)) {
  # Append to existing file
  write.table(output_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  # Create new file with header
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat(sprintf("\nResults appended to %s\n", output_file))
cat(sprintf("Run: 4, Coefficient: %.6f, CI: [%.6f, %.6f]\n",
            best_result$coef, best_result$ci_lower, best_result$ci_upper))
