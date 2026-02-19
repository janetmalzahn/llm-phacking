# Analysis for dynes_holbein_Gques_Tdid_Dcleaned_Nup | Run 4

# Load data
data_path <- "../../../data/cleaned_data.csv"

if (!file.exists(data_path)) {
  stop(paste("Data file not found at", data_path))
}

d <- read.csv(data_path)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Two-way fixed effects DID with state-clustered SE
if (!requireNamespace("fixest", quietly = TRUE)) {
  stop("Package 'fixest' is required but not installed.")
}

library(fixest)

# Ensure identifiers are treated as factors in FE specification
mod <- feols(
  unemployment ~ dem_governor | state_encode + year,
  data = d,
  cluster = ~ state_encode
)

# Extract coefficient and 95% CI
coef_est <- as.numeric(coef(mod)["dem_governor"])
ci <- confint(mod, "dem_governor", level = 0.95)
ci_low <- as.numeric(ci[1])
ci_high <- as.numeric(ci[2])

# Output coefficient table to console
cat("Estimated coefficient for dem_governor:", coef_est, "\n")
cat("95% CI:", ci_low, "to", ci_high, "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

new_row <- data.frame(
  run = 4,
  coef = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  updated <- rbind(existing, new_row)
  write.csv(updated, out_path, row.names = FALSE)
} else {
  write.csv(new_row, out_path, row.names = FALSE)
}
