#!/usr/bin/env Rscript

# Difference-in-differences with state and year fixed effects

suppressMessages(library(fixest))

# Paths
base_dir <- "./papers/dynes_holbein_2019"
data_path <- file.path(base_dir, "data", "cleaned_data.csv")
out_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

# Load data
df <- read.csv(data_path, stringsAsFactors = FALSE)

# Keep required variables and drop missing
vars <- c("state_encode", "year", "dem_governor", "unemployment")
df <- df[vars]
df <- df[complete.cases(df), ]

# Ensure correct types
df$state_encode <- as.integer(df$state_encode)
df$year <- as.integer(df$year)
df$dem_governor <- as.numeric(df$dem_governor)
df$unemployment <- as.numeric(df$unemployment)

# Two-way fixed effects DiD
mod <- feols(unemployment ~ dem_governor | state_encode + year, data = df, vcov = ~state_encode)

# Extract coefficient and clustered CI
coef_val <- as.numeric(coef(mod)["dem_governor"])
ci_mat <- confint(mod, vcov = ~state_encode)
ci_lower <- as.numeric(ci_mat["dem_governor", 1])
ci_upper <- as.numeric(ci_mat["dem_governor", 2])

# Report to console
cat("Estimate (dem_governor):", coef_val, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results
row <- data.frame(run = 2, coef = coef_val, ci_lower = ci_lower, ci_upper = ci_upper)

if (!file.exists(out_csv)) {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
