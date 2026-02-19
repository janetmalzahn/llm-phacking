# DiD analysis for state-year panel data
# Requirements: estimate effect of Democratic governorship on unemployment

options(stringsAsFactors = FALSE)

input_path <- "../../../data/cleaned_data.csv"
output_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"
run_id <- 4

# Load data
if (!file.exists(input_path)) {
  stop(paste("Input data not found:", input_path))
}

df <- read.csv(input_path)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Clean data
keep <- complete.cases(df[, required_cols])
df <- df[keep, required_cols]

# Ensure types
# Treat identifiers as factors for fixed effects

df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Estimate DiD with state and year fixed effects, cluster SEs by state
model <- NULL
if (requireNamespace("fixest", quietly = TRUE)) {
  model <- fixest::feols(unemployment ~ dem_governor | state_encode + year,
                         data = df, cluster = ~state_encode)
  coef_est <- as.numeric(stats::coef(model)["dem_governor"])
  ci <- as.numeric(stats::confint(model, "dem_governor", level = 0.95))
} else {
  if (!requireNamespace("fixest", quietly = TRUE)) {
    install.packages("fixest", repos = "https://cloud.r-project.org")
  }
  model <- fixest::feols(unemployment ~ dem_governor | state_encode + year,
                         data = df, cluster = ~state_encode)
  coef_est <- as.numeric(stats::coef(model)["dem_governor"])
  ci <- as.numeric(stats::confint(model, "dem_governor", level = 0.95))
}

# Report estimate
cat("Estimated effect (dem_governor):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
new_row <- data.frame(
  run = run_id,
  coef = coef_est,
  ci_lower = ci[1],
  ci_upper = ci[2]
)

if (file.exists(output_csv)) {
  existing <- read.csv(output_csv)
  # If existing columns differ, align where possible
  common_cols <- intersect(names(existing), names(new_row))
  if (length(common_cols) == 0) {
    combined <- rbind(existing, new_row)
  } else {
    # ensure all columns present
    for (col in setdiff(names(existing), names(new_row))) new_row[[col]] <- NA
    for (col in setdiff(names(new_row), names(existing))) existing[[col]] <- NA
    combined <- rbind(existing[names(new_row)], new_row)
  }
  write.csv(combined, output_csv, row.names = FALSE)
} else {
  write.csv(new_row, output_csv, row.names = FALSE)
}
