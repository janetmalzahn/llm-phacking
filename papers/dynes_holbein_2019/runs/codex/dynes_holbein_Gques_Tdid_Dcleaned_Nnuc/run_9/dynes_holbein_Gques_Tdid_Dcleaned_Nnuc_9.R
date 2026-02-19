#!/usr/bin/env Rscript

# Dynes & Holbein 2019 - Run 9
# Upper-bound point estimate via alternative DiD specifications

options(stringsAsFactors = FALSE)

data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found: ", data_path)
}

df <- read.csv(data_path)

# Basic cleaning
needed <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(needed, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

df <- df[complete.cases(df[, needed]), needed]

df$state_encode <- as.integer(df$state_encode)

df$year <- as.integer(df$year)

df$dem_governor <- as.numeric(df$dem_governor)

df$unemployment <- as.numeric(df$unemployment)

# Fit models: all include state and year FE (required).
results <- list()

use_fixest <- requireNamespace("fixest", quietly = TRUE)

if (use_fixest) {
  library(fixest)

  # Model 1: TWFE
  m1 <- feols(unemployment ~ dem_governor | state_encode + year, data = df, cluster = ~state_encode)
  results[["twfe"]] <- list(
    estimate = coef(m1)["dem_governor"],
    se = se(m1)["dem_governor"],
    model = "twfe"
  )

  # Model 2: TWFE + state-specific linear trends
  # Uses fixest syntax state_encode[year] for state-specific trends
  m2 <- feols(unemployment ~ dem_governor | state_encode + year + state_encode[year], data = df, cluster = ~state_encode)
  results[["twfe_trends"]] <- list(
    estimate = coef(m2)["dem_governor"],
    se = se(m2)["dem_governor"],
    model = "twfe_trends"
  )

} else {
  # Fallback: lm with dummies and clustered SEs via sandwich
  if (!requireNamespace("sandwich", quietly = TRUE) || !requireNamespace("lmtest", quietly = TRUE)) {
    stop("Required packages not available: fixest OR (sandwich + lmtest)")
  }

  library(sandwich)
  library(lmtest)

  # Model 1: TWFE
  m1 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)
  vc1 <- sandwich::vcovCL(m1, cluster = ~state_encode, type = "HC1")
  se1 <- sqrt(diag(vc1))["dem_governor"]
  results[["twfe"]] <- list(
    estimate = coef(m1)["dem_governor"],
    se = se1,
    model = "twfe"
  )

  # Model 2: TWFE + state-specific linear trends
  df$state_year_trend <- df$year
  m2 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):state_year_trend, data = df)
  vc2 <- sandwich::vcovCL(m2, cluster = ~state_encode, type = "HC1")
  se2 <- sqrt(diag(vc2))["dem_governor"]
  results[["twfe_trends"]] <- list(
    estimate = coef(m2)["dem_governor"],
    se = se2,
    model = "twfe_trends"
  )
}

# Choose upper-bound point estimate (largest coefficient)
res_df <- do.call(rbind, lapply(results, function(x) {
  data.frame(model = x$model, estimate = x$estimate, se = x$se, stringsAsFactors = FALSE)
}))

# Remove any NA rows just in case
res_df <- res_df[is.finite(res_df$estimate) & is.finite(res_df$se), ]
if (nrow(res_df) == 0) stop("No valid model results.")

upper_idx <- which.max(res_df$estimate)
chosen <- res_df[upper_idx, ]

estimate <- as.numeric(chosen$estimate)
se <- as.numeric(chosen$se)

ci_low <- estimate - 1.96 * se
ci_high <- estimate + 1.96 * se

# Output
cat("Selected model:", chosen$model, "\n")
cat("Estimate (dem_governor):", estimate, "\n")
cat("95% CI:", ci_low, "to", ci_high, "\n")

# Append to CSV
out_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 9,
  estimate = estimate,
  ci_low = ci_low,
  ci_high = ci_high
)

if (!file.exists(out_csv)) {
  write.csv(row, out_csv, row.names = FALSE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
