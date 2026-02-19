# Difference-in-differences with state and year fixed effects

input_path <- "../../../data/cleaned_data.csv"

# Load data
if (!file.exists(input_path)) {
  stop(paste("Data file not found:", input_path))
}

df <- read.csv(input_path)

required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Ensure types

df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Fit DID model with state and year fixed effects
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Compute standard errors (clustered by state if available)
use_cluster <- FALSE
se <- NULL
if (requireNamespace("sandwich", quietly = TRUE)) {
  # Try clustered SE by state
  try({
    vc <- sandwich::vcovCL(model, cluster = df$state_encode)
    se <- sqrt(diag(vc))
    use_cluster <- TRUE
  }, silent = TRUE)
}

if (is.null(se)) {
  vc <- vcov(model)
  se <- sqrt(diag(vc))
}

coef_est <- unname(coef(model)["dem_governor"])
se_est <- unname(se["dem_governor"])

# 95% CI
ci_low <- coef_est - 1.96 * se_est
ci_high <- coef_est + 1.96 * se_est

# Write outputs
output_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

out_row <- data.frame(
  run = 7,
  estimate = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (!file.exists(output_csv)) {
  write.csv(out_row, output_csv, row.names = FALSE)
} else {
  existing <- read.csv(output_csv)
  combined <- rbind(existing, out_row)
  write.csv(combined, output_csv, row.names = FALSE)
}

# Print key result
cat("dem_governor coefficient:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("Clustered SE used:", use_cluster, "\n")
