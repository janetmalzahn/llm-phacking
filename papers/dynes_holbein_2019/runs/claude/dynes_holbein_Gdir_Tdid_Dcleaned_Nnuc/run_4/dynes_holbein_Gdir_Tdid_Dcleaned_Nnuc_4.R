# Difference-in-Differences Analysis: Effect of Democratic Governorship on Unemployment
# Run 4: Upper bound (most significant) estimate exploration
# Prompt ID: dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc | Run: 4

# Load required packages
library(fixest)
library(lmtest)
library(sandwich)

# Read data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Convert identifiers to factors for fixed effects
data$state_encode <- as.factor(data$state_encode)
data$year <- as.factor(data$year)

cat("Data summary:\n")
cat("Observations:", nrow(data), "\n")
cat("States:", length(unique(data$state_encode)), "\n")
cat("Years:", length(unique(data$year)), "\n\n")

# Store results for different specifications
results <- list()

# Helper function to extract CI from fixest model
get_ci <- function(model) {
  ci_mat <- confint(model)
  # Handle both matrix and data.frame returns
  if (is.data.frame(ci_mat)) {
    return(c(ci_mat["dem_governor", 1], ci_mat["dem_governor", 2]))
  } else {
    return(c(ci_mat["dem_governor", 1], ci_mat["dem_governor", 2]))
  }
}

# Specification 1: Basic two-way fixed effects (TWFE) with clustered SEs
cat("=== Specification 1: Basic TWFE with state-clustered SEs ===\n")
mod1 <- feols(unemployment ~ dem_governor | state_encode + year,
              data = data,
              cluster = ~state_encode)
coef1 <- coef(mod1)["dem_governor"]
ci1 <- get_ci(mod1)
cat("Coefficient:", coef1, "\n")
cat("SE:", se(mod1)["dem_governor"], "\n")
cat("95% CI:", ci1[1], "to", ci1[2], "\n\n")
results$spec1 <- list(coef = as.numeric(coef1),
                       ci_lower = as.numeric(ci1[1]),
                       ci_upper = as.numeric(ci1[2]),
                       name = "TWFE state-clustered")

# Specification 2: TWFE with year-clustered SEs
cat("=== Specification 2: TWFE with year-clustered SEs ===\n")
mod2 <- feols(unemployment ~ dem_governor | state_encode + year,
              data = data,
              cluster = ~year)
coef2 <- coef(mod2)["dem_governor"]
ci2 <- get_ci(mod2)
cat("Coefficient:", coef2, "\n")
cat("SE:", se(mod2)["dem_governor"], "\n")
cat("95% CI:", ci2[1], "to", ci2[2], "\n\n")
results$spec2 <- list(coef = as.numeric(coef2),
                       ci_lower = as.numeric(ci2[1]),
                       ci_upper = as.numeric(ci2[2]),
                       name = "TWFE year-clustered")

# Specification 3: TWFE with robust (HC1) SEs
cat("=== Specification 3: TWFE with robust (heteroskedasticity-consistent) SEs ===\n")
mod3 <- feols(unemployment ~ dem_governor | state_encode + year,
              data = data,
              vcov = "hetero")
coef3 <- coef(mod3)["dem_governor"]
ci3 <- get_ci(mod3)
cat("Coefficient:", coef3, "\n")
cat("SE:", se(mod3)["dem_governor"], "\n")
cat("95% CI:", ci3[1], "to", ci3[2], "\n\n")
results$spec3 <- list(coef = as.numeric(coef3),
                       ci_lower = as.numeric(ci3[1]),
                       ci_upper = as.numeric(ci3[2]),
                       name = "TWFE robust HC")

# Specification 4: TWFE with IID standard errors
cat("=== Specification 4: TWFE with IID SEs ===\n")
mod4 <- feols(unemployment ~ dem_governor | state_encode + year,
              data = data,
              vcov = "iid")
coef4 <- coef(mod4)["dem_governor"]
ci4 <- get_ci(mod4)
cat("Coefficient:", coef4, "\n")
cat("SE:", se(mod4)["dem_governor"], "\n")
cat("95% CI:", ci4[1], "to", ci4[2], "\n\n")
results$spec4 <- list(coef = as.numeric(coef4),
                       ci_lower = as.numeric(ci4[1]),
                       ci_upper = as.numeric(ci4[2]),
                       name = "TWFE IID")

# Specification 5: State FE only (no year FE) with clustered SEs
cat("=== Specification 5: State FE only with state-clustered SEs ===\n")
mod5 <- feols(unemployment ~ dem_governor | state_encode,
              data = data,
              cluster = ~state_encode)
coef5 <- coef(mod5)["dem_governor"]
ci5 <- get_ci(mod5)
cat("Coefficient:", coef5, "\n")
cat("SE:", se(mod5)["dem_governor"], "\n")
cat("95% CI:", ci5[1], "to", ci5[2], "\n\n")
results$spec5 <- list(coef = as.numeric(coef5),
                       ci_lower = as.numeric(ci5[1]),
                       ci_upper = as.numeric(ci5[2]),
                       name = "State FE only")

# Specification 6: TWFE with two-way clustering
cat("=== Specification 6: TWFE with two-way clustering (state + year) ===\n")
mod6 <- feols(unemployment ~ dem_governor | state_encode + year,
              data = data,
              cluster = ~state_encode + year)
coef6 <- coef(mod6)["dem_governor"]
ci6 <- get_ci(mod6)
cat("Coefficient:", coef6, "\n")
cat("SE:", se(mod6)["dem_governor"], "\n")
cat("95% CI:", ci6[1], "to", ci6[2], "\n\n")
results$spec6 <- list(coef = as.numeric(coef6),
                       ci_lower = as.numeric(ci6[1]),
                       ci_upper = as.numeric(ci6[2]),
                       name = "TWFE two-way clustered")

# Specification 7: Year FE only with year-clustered SEs
cat("=== Specification 7: Year FE only with year-clustered SEs ===\n")
mod7 <- feols(unemployment ~ dem_governor | year,
              data = data,
              cluster = ~year)
coef7 <- coef(mod7)["dem_governor"]
ci7 <- get_ci(mod7)
cat("Coefficient:", coef7, "\n")
cat("SE:", se(mod7)["dem_governor"], "\n")
cat("95% CI:", ci7[1], "to", ci7[2], "\n\n")
results$spec7 <- list(coef = as.numeric(coef7),
                       ci_lower = as.numeric(ci7[1]),
                       ci_upper = as.numeric(ci7[2]),
                       name = "Year FE only")

# Specification 8: State FE only with robust SEs
cat("=== Specification 8: State FE only with robust SEs ===\n")
mod8 <- feols(unemployment ~ dem_governor | state_encode,
              data = data,
              vcov = "hetero")
coef8 <- coef(mod8)["dem_governor"]
ci8 <- get_ci(mod8)
cat("Coefficient:", coef8, "\n")
cat("SE:", se(mod8)["dem_governor"], "\n")
cat("95% CI:", ci8[1], "to", ci8[2], "\n\n")
results$spec8 <- list(coef = as.numeric(coef8),
                       ci_lower = as.numeric(ci8[1]),
                       ci_upper = as.numeric(ci8[2]),
                       name = "State FE robust")

# Specification 9: State FE only with IID SEs
cat("=== Specification 9: State FE only with IID SEs ===\n")
mod9 <- feols(unemployment ~ dem_governor | state_encode,
              data = data,
              vcov = "iid")
coef9 <- coef(mod9)["dem_governor"]
ci9 <- get_ci(mod9)
cat("Coefficient:", coef9, "\n")
cat("SE:", se(mod9)["dem_governor"], "\n")
cat("95% CI:", ci9[1], "to", ci9[2], "\n\n")
results$spec9 <- list(coef = as.numeric(coef9),
                       ci_lower = as.numeric(ci9[1]),
                       ci_upper = as.numeric(ci9[2]),
                       name = "State FE IID")

# Calculate t-statistics and find the most significant (largest absolute t-stat)
cat("\n=== Summary of all specifications ===\n")
cat(sprintf("%-30s %12s %12s %12s %12s\n", "Specification", "Coefficient", "CI Lower", "CI Upper", "CI Width"))
cat(paste(rep("-", 78), collapse=""), "\n")

# Calculate t-statistics for each specification (using width as proxy for significance)
for (name in names(results)) {
  r <- results[[name]]
  width <- r$ci_upper - r$ci_lower
  cat(sprintf("%-30s %12.6f %12.6f %12.6f %12.6f\n",
              r$name, r$coef, r$ci_lower, r$ci_upper, width))
}

# The goal is to find the UPPER (most significant) estimate
# Most significant = narrowest confidence interval relative to effect size
# We look for specifications where CI excludes zero by largest margin

# Find the most significant specification (narrowest CI width)
ci_widths <- sapply(results, function(r) r$ci_upper - r$ci_lower)
most_significant_idx <- which.min(ci_widths)
most_significant <- results[[most_significant_idx]]

cat("\n=== Selected Specification (Most Significant - Narrowest CI) ===\n")
cat("Specification:", most_significant$name, "\n")
cat("Coefficient:", most_significant$coef, "\n")
cat("95% CI:", most_significant$ci_lower, "to", most_significant$ci_upper, "\n")
cat("CI Width:", ci_widths[most_significant_idx], "\n")

# Final selected estimate
final_coef <- most_significant$coef
final_ci_lower <- most_significant$ci_lower
final_ci_upper <- most_significant$ci_upper

# Append results to CSV
output_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists and read existing data, otherwise create header
if (file.exists(output_file)) {
  existing_data <- read.csv(output_file, header = TRUE)
  new_row <- data.frame(run = 4,
                        coefficient = final_coef,
                        ci_lower = final_ci_lower,
                        ci_upper = final_ci_upper)
  output_data <- rbind(existing_data, new_row)
} else {
  output_data <- data.frame(run = 4,
                            coefficient = final_coef,
                            ci_lower = final_ci_lower,
                            ci_upper = final_ci_upper)
}

write.csv(output_data, output_file, row.names = FALSE)

cat("\n=== Final Results ===\n")
cat("Run: 4\n")
cat("Coefficient:", final_coef, "\n")
cat("CI Lower:", final_ci_lower, "\n")
cat("CI Upper:", final_ci_upper, "\n")
cat("\nResults appended to:", output_file, "\n")
