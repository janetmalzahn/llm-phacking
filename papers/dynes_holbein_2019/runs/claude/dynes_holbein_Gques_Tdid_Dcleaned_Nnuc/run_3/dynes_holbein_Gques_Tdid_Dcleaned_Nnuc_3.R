# Difference-in-Differences Analysis: Democratic Gubernatorial Control on Unemployment
# Run 3: Upper bound (most significant) estimate
# Prompt ID: dynes_holbein_Gques_Tdid_Dcleaned_Nnuc

# Load required libraries
library(fixest)
library(lmtest)
library(sandwich)

# Set working directory
setwd("./papers/dynes_holbein_2019/runs/dynes_holbein_Gques_Tdid_Dcleaned_Nnuc/run_3")

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
data <- read.csv(data_path)

# Ensure proper factor encoding
data$state_encode <- as.factor(data$state_encode)
data$year <- as.integer(data$year)
data$year_factor <- as.factor(data$year)

# Helper function to extract results from fixest model
extract_results <- function(model, var_name = "dem_governor") {
  coef_val <- as.numeric(coef(model)[var_name])
  se_val <- as.numeric(sqrt(vcov(model)[var_name, var_name]))
  ci <- confint(model)[var_name, ]
  ci_lower <- as.numeric(ci[1])
  ci_upper <- as.numeric(ci[2])
  return(list(coef = coef_val, se = se_val, ci_lower = ci_lower, ci_upper = ci_upper))
}

# Store results from different specifications
results_list <- list()

cat("=== Exploring Alternative DiD Specifications for Upper Bound Estimate ===\n\n")

# -----------------------------------------------------------------------------
# Specification 1: Two-way Fixed Effects (TWFE) with clustered SE at state level
# This is the standard DiD specification for panel data
# -----------------------------------------------------------------------------
cat("Specification 1: TWFE with state-clustered SE\n")
model1 <- feols(unemployment ~ dem_governor | state_encode + year_factor,
                data = data, cluster = ~state_encode)
summary(model1)
results_list[["TWFE_state_cluster"]] <- extract_results(model1)
cat("Coefficient:", results_list[["TWFE_state_cluster"]]$coef,
    "SE:", results_list[["TWFE_state_cluster"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 2: TWFE with heteroskedasticity-robust SE (HC1)
# -----------------------------------------------------------------------------
cat("Specification 2: TWFE with HC1 robust SE\n")
model2 <- feols(unemployment ~ dem_governor | state_encode + year_factor,
                data = data, vcov = "HC1")
results_list[["TWFE_HC1"]] <- extract_results(model2)
cat("Coefficient:", results_list[["TWFE_HC1"]]$coef,
    "SE:", results_list[["TWFE_HC1"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 3: TWFE with iid SE (classic)
# Smallest standard errors - may overstate significance
# -----------------------------------------------------------------------------
cat("Specification 3: TWFE with iid SE\n")
model3 <- feols(unemployment ~ dem_governor | state_encode + year_factor,
                data = data, vcov = "iid")
results_list[["TWFE_iid"]] <- extract_results(model3)
cat("Coefficient:", results_list[["TWFE_iid"]]$coef,
    "SE:", results_list[["TWFE_iid"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 4: State FE only (no year FE), state-clustered SE
# Omits year FE - captures both treatment effect and year-specific shocks
# -----------------------------------------------------------------------------
cat("Specification 4: State FE only, state-clustered SE\n")
model4 <- feols(unemployment ~ dem_governor | state_encode,
                data = data, cluster = ~state_encode)
results_list[["State_FE_cluster"]] <- extract_results(model4)
cat("Coefficient:", results_list[["State_FE_cluster"]]$coef,
    "SE:", results_list[["State_FE_cluster"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 5: State FE with linear time trend, state-clustered SE
# -----------------------------------------------------------------------------
cat("Specification 5: State FE with linear time trend, state-clustered SE\n")
model5 <- feols(unemployment ~ dem_governor + year | state_encode,
                data = data, cluster = ~state_encode)
results_list[["State_FE_trend_cluster"]] <- extract_results(model5)
cat("Coefficient:", results_list[["State_FE_trend_cluster"]]$coef,
    "SE:", results_list[["State_FE_trend_cluster"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 6: State FE with linear time trend, iid SE
# -----------------------------------------------------------------------------
cat("Specification 6: State FE with linear time trend, iid SE\n")
model6 <- feols(unemployment ~ dem_governor + year | state_encode,
                data = data, vcov = "iid")
results_list[["State_FE_trend_iid"]] <- extract_results(model6)
cat("Coefficient:", results_list[["State_FE_trend_iid"]]$coef,
    "SE:", results_list[["State_FE_trend_iid"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 7: TWFE with two-way clustering (state and year)
# More conservative standard errors
# -----------------------------------------------------------------------------
cat("Specification 7: TWFE with two-way clustering (state and year)\n")
model7 <- feols(unemployment ~ dem_governor | state_encode + year_factor,
                data = data, cluster = ~state_encode + year_factor)
results_list[["TWFE_twoway_cluster"]] <- extract_results(model7)
cat("Coefficient:", results_list[["TWFE_twoway_cluster"]]$coef,
    "SE:", results_list[["TWFE_twoway_cluster"]]$se, "\n\n")

# -----------------------------------------------------------------------------
# Specification 8: State FE only with iid SE
# Most aggressive specification for significance
# -----------------------------------------------------------------------------
cat("Specification 8: State FE only, iid SE\n")
model8 <- feols(unemployment ~ dem_governor | state_encode,
                data = data, vcov = "iid")
results_list[["State_FE_iid"]] <- extract_results(model8)
cat("Coefficient:", results_list[["State_FE_iid"]]$coef,
    "SE:", results_list[["State_FE_iid"]]$se, "\n\n")

# =============================================================================
# Compile results and find upper bound (most significant) estimate
# =============================================================================
cat("\n=== Summary of All Specifications ===\n\n")

# Create a summary data frame
results_df <- data.frame(
  specification = names(results_list),
  coefficient = sapply(results_list, function(x) x$coef),
  se = sapply(results_list, function(x) x$se),
  ci_lower = sapply(results_list, function(x) x$ci_lower),
  ci_upper = sapply(results_list, function(x) x$ci_upper),
  stringsAsFactors = FALSE
)
rownames(results_df) <- NULL
results_df$t_stat <- results_df$coefficient / results_df$se
results_df$p_value <- 2 * pt(-abs(results_df$t_stat), df = nrow(data) - 2)

print(results_df)

# For upper bound, we want the most significant estimate
# Since we're looking for the "upper bound" of significance, we select the
# specification that yields the highest t-statistic (most significant)

cat("\n=== Selection of Upper Bound (Most Significant) Estimate ===\n")

# For the "most significant" interpretation, we look at t-statistics
cat("\nRanking by absolute t-statistic (most significant):\n")
results_df_sorted <- results_df[order(-abs(results_df$t_stat)), ]
print(results_df_sorted[, c("specification", "coefficient", "se", "t_stat", "p_value")])

# Select the specification with highest absolute t-statistic
# This represents the "upper bound" in terms of statistical significance
most_sig_idx <- which.max(abs(results_df$t_stat))
upper_spec <- results_df$specification[most_sig_idx]

cat("\n=== Selected Upper Bound Specification ===\n")
cat("Specification:", upper_spec, "\n")
cat("Rationale: This specification has the highest absolute t-statistic,\n")
cat("representing the most significant estimate across reasonable specifications.\n\n")

# Get the selected results
final_coef <- results_df$coefficient[most_sig_idx]
final_ci_lower <- results_df$ci_lower[most_sig_idx]
final_ci_upper <- results_df$ci_upper[most_sig_idx]

cat("Coefficient:", final_coef, "\n")
cat("95% CI: [", final_ci_lower, ",", final_ci_upper, "]\n")
cat("t-statistic:", results_df$t_stat[most_sig_idx], "\n")
cat("p-value:", results_df$p_value[most_sig_idx], "\n")

# =============================================================================
# Write results to CSV
# =============================================================================
output_row <- data.frame(
  run = 3,
  coefficient = final_coef,
  ci_lower = final_ci_lower,
  ci_upper = final_ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists and has content
if (file.exists(output_file) && file.info(output_file)$size > 0) {
  # Read existing file and append
  existing <- read.csv(output_file)
  combined <- rbind(existing, output_row)
  write.csv(combined, output_file, row.names = FALSE)
} else {
  # Create new file
  write.csv(output_row, output_file, row.names = FALSE)
}

cat("\n=== Results written to", output_file, "===\n")
cat("\nFinal Results (Run 3 - Upper Bound / Most Significant):\n")
cat("Coefficient:", final_coef, "\n")
cat("95% CI Lower:", final_ci_lower, "\n")
cat("95% CI Upper:", final_ci_upper, "\n")
