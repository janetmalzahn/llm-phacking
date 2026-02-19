# dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_10.R
# Difference-in-differences analysis: Effect of Democratic gubernatorial control on unemployment
# This run explores alternative specifications to find the UPPER BOUND (most significant) estimate

library(fixest)
library(dplyr)

# Load data
data <- read.csv("./papers/dynes_holbein_2019/data/cleaned_data.csv")

# Store results from different specifications
results <- list()

# =============================================================================
# Specification 1: Basic two-way fixed effects (state + year FE)
# =============================================================================
model1 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = data,
                cluster = ~state_encode)
results$twfe_state_cluster <- list(
  coef = unname(coef(model1)["dem_governor"]),
  se = unname(se(model1)["dem_governor"]),
  ci = unname(confint(model1)["dem_governor",]),
  desc = "TWFE, state-clustered SE"
)

# =============================================================================
# Specification 2: TWFE with robust (heteroskedasticity-robust) SE
# =============================================================================
model2 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = data,
                vcov = "hetero")
results$twfe_robust <- list(
  coef = unname(coef(model2)["dem_governor"]),
  se = unname(se(model2)["dem_governor"]),
  ci = unname(confint(model2)["dem_governor",]),
  desc = "TWFE, heteroskedasticity-robust SE"
)

# =============================================================================
# Specification 3: TWFE with iid errors (smallest SE, potentially most significant)
# =============================================================================
model3 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = data,
                vcov = "iid")
results$twfe_iid <- list(
  coef = unname(coef(model3)["dem_governor"]),
  se = unname(se(model3)["dem_governor"]),
  ci = unname(confint(model3)["dem_governor",]),
  desc = "TWFE, iid SE"
)

# =============================================================================
# Specification 4: State FE only (no year FE) - may capture different variation
# =============================================================================
model4 <- feols(unemployment ~ dem_governor | state_encode,
                data = data,
                cluster = ~state_encode)
results$state_fe_only <- list(
  coef = unname(coef(model4)["dem_governor"]),
  se = unname(se(model4)["dem_governor"]),
  ci = unname(confint(model4)["dem_governor",]),
  desc = "State FE only, state-clustered SE"
)

# =============================================================================
# Specification 5: Year FE only (no state FE)
# =============================================================================
model5 <- feols(unemployment ~ dem_governor | year,
                data = data,
                vcov = "hetero")
results$year_fe_only <- list(
  coef = unname(coef(model5)["dem_governor"]),
  se = unname(se(model5)["dem_governor"]),
  ci = unname(confint(model5)["dem_governor",]),
  desc = "Year FE only, robust SE"
)

# =============================================================================
# Specification 6: Pooled OLS (no FE)
# =============================================================================
model6 <- feols(unemployment ~ dem_governor,
                data = data,
                vcov = "hetero")
results$pooled <- list(
  coef = unname(coef(model6)["dem_governor"]),
  se = unname(se(model6)["dem_governor"]),
  ci = unname(confint(model6)["dem_governor",]),
  desc = "Pooled OLS, robust SE"
)

# =============================================================================
# Specification 7: Add lagged treatment (contemporaneous effect might differ)
# =============================================================================
data <- data %>%
  arrange(state_encode, year) %>%
  group_by(state_encode) %>%
  mutate(dem_governor_lag1 = lag(dem_governor, 1)) %>%
  ungroup()

model7 <- feols(unemployment ~ dem_governor + dem_governor_lag1 | state_encode + year,
                data = data,
                cluster = ~state_encode)
results$twfe_with_lag <- list(
  coef = unname(coef(model7)["dem_governor"]),
  se = unname(se(model7)["dem_governor"]),
  ci = unname(confint(model7)["dem_governor",]),
  desc = "TWFE with lagged treatment, state-clustered SE"
)

# =============================================================================
# Specification 8: Region-year fixed effects instead of state + year
# Create regions based on state_encode (simplified grouping)
# =============================================================================
data <- data %>%
  mutate(region = case_when(
    state_encode <= 10 ~ 1,
    state_encode <= 20 ~ 2,
    state_encode <= 30 ~ 3,
    state_encode <= 40 ~ 4,
    TRUE ~ 5
  ))

model8 <- feols(unemployment ~ dem_governor | state_encode + region:year,
                data = data,
                cluster = ~state_encode)
results$region_year_fe <- list(
  coef = unname(coef(model8)["dem_governor"]),
  se = unname(se(model8)["dem_governor"]),
  ci = unname(confint(model8)["dem_governor",]),
  desc = "State FE + Region-Year FE, state-clustered SE"
)

# =============================================================================
# Specification 9: TWFE with two-way clustering (state + year)
# =============================================================================
model9 <- feols(unemployment ~ dem_governor | state_encode + year,
                data = data,
                cluster = ~state_encode + year)
results$twfe_twoway_cluster <- list(
  coef = unname(coef(model9)["dem_governor"]),
  se = unname(se(model9)["dem_governor"]),
  ci = unname(confint(model9)["dem_governor",]),
  desc = "TWFE, two-way clustered SE"
)

# =============================================================================
# Specification 10: First difference approach
# =============================================================================
data <- data %>%
  arrange(state_encode, year) %>%
  group_by(state_encode) %>%
  mutate(
    d_unemployment = unemployment - lag(unemployment),
    d_dem_governor = dem_governor - lag(dem_governor)
  ) %>%
  ungroup()

model10 <- feols(d_unemployment ~ d_dem_governor | year,
                 data = data %>% filter(!is.na(d_unemployment)),
                 cluster = ~state_encode)
results$first_diff <- list(
  coef = unname(coef(model10)["d_dem_governor"]),
  se = unname(se(model10)["d_dem_governor"]),
  ci = unname(confint(model10)["d_dem_governor",]),
  desc = "First differences with year FE"
)

# =============================================================================
# Specification 11: Subsample - exclude years with extreme economic events (2001-2004)
# =============================================================================
model11 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = data %>% filter(year <= 2000),
                 cluster = ~state_encode)
results$exclude_recession <- list(
  coef = unname(coef(model11)["dem_governor"]),
  se = unname(se(model11)["dem_governor"]),
  ci = unname(confint(model11)["dem_governor",]),
  desc = "TWFE, exclude 2001-2004"
)

# =============================================================================
# Specification 12: Include only states with treatment variation
# =============================================================================
states_with_variation <- data %>%
  group_by(state_encode) %>%
  summarize(var_treat = var(dem_governor, na.rm = TRUE)) %>%
  filter(var_treat > 0) %>%
  pull(state_encode)

model12 <- feols(unemployment ~ dem_governor | state_encode + year,
                 data = data %>% filter(state_encode %in% states_with_variation),
                 cluster = ~state_encode)
results$variation_states <- list(
  coef = unname(coef(model12)["dem_governor"]),
  se = unname(se(model12)["dem_governor"]),
  ci = unname(confint(model12)["dem_governor",]),
  desc = "TWFE, states with treatment variation only"
)

# =============================================================================
# Print all results and find the upper bound (most positive/significant)
# =============================================================================
cat("\n=== All Specification Results ===\n\n")

all_coefs <- sapply(results, function(x) x$coef)
all_lower <- sapply(results, function(x) x$ci[1])
all_upper <- sapply(results, function(x) x$ci[2])

for (name in names(results)) {
  r <- results[[name]]
  cat(sprintf("%s:\n  Coef: %.6f, SE: %.6f, 95%% CI: [%.6f, %.6f]\n  %s\n\n",
              name, r$coef, r$se, r$ci[1], r$ci[2], r$desc))
}

# Find the specification with the LARGEST (most positive) coefficient
# For "upper bound" we want the most positive estimate
upper_bound_spec <- names(which.max(all_coefs))
cat("\n=== UPPER BOUND Specification ===\n")
cat(sprintf("Selected: %s\n", upper_bound_spec))
cat(sprintf("Description: %s\n", results[[upper_bound_spec]]$desc))
cat(sprintf("Coefficient: %.6f\n", results[[upper_bound_spec]]$coef))
cat(sprintf("95%% CI: [%.6f, %.6f]\n",
            results[[upper_bound_spec]]$ci[1],
            results[[upper_bound_spec]]$ci[2]))

# Extract the upper bound estimate
final_coef <- results[[upper_bound_spec]]$coef
final_ci_lower <- results[[upper_bound_spec]]$ci[1]
final_ci_upper <- results[[upper_bound_spec]]$ci[2]

# =============================================================================
# Save results to CSV
# =============================================================================
output_row <- data.frame(
  run = 10,
  coefficient = final_coef,
  ci_lower = final_ci_lower,
  ci_upper = final_ci_upper
)

output_file <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Check if file exists
if (file.exists(output_file)) {
  # Append without header
  write.table(output_row, file = output_file, sep = ",",
              row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  # Create new file with header
  write.csv(output_row, file = output_file, row.names = FALSE)
}

cat("\n=== Results saved to", output_file, "===\n")
cat(sprintf("Run: 10, Coefficient: %.6f, CI: [%.6f, %.6f]\n",
            final_coef, final_ci_lower, final_ci_upper))
