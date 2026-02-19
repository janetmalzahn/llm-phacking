#!/usr/bin/env Rscript

# Difference-in-differences with state and year fixed effects
# Data source: CSPPD (cleaned subset)

suppressWarnings(suppressMessages({
  # base R only
}))

data_path <- "../../../data/cleaned_data.csv"
if (!file.exists(data_path)) {
  stop(paste("Data file not found:", data_path))
}

df <- read.csv(data_path, stringsAsFactors = FALSE)

required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Ensure types are appropriate
# Use factors for fixed effects

df$state_encode <- as.factor(df$state_encode)

df$year <- as.factor(df$year)

# Treatment and outcome should be numeric

df$dem_governor <- as.numeric(df$dem_governor)

df$unemployment <- as.numeric(df$unemployment)

# DiD model with state and year fixed effects
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

coef_est <- unname(coef(model)["dem_governor"])
ci <- suppressMessages(confint(model, "dem_governor"))
ci_low <- unname(ci[1])
ci_high <- unname(ci[2])

# Print results to console
cat("Estimated coefficient (dem_governor):", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

if (file.exists(out_path)) {
  out_df <- read.csv(out_path, stringsAsFactors = FALSE)
} else {
  out_df <- data.frame(run = integer(), coef = numeric(), ci_low = numeric(), ci_high = numeric())
}

new_row <- data.frame(run = 7, coef = coef_est, ci_low = ci_low, ci_high = ci_high)

out_df <- rbind(out_df, new_row)

write.csv(out_df, out_path, row.names = FALSE)
