# Difference-in-differences with state and year fixed effects

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

if (!file.exists(input_path)) {
  stop("Input data not found: ", input_path)
}

df <- read.csv(input_path)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Extract coefficient and confidence interval for dem_governor
coef_est <- coef(model)["dem_governor"]
ci <- confint(model)["dem_governor", ]

# Report in console
cat("Coefficient (dem_governor):", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"

row_to_add <- data.frame(
  run = 3,
  coef = as.numeric(coef_est),
  ci_lower = as.numeric(ci[1]),
  ci_upper = as.numeric(ci[2])
)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  combined <- rbind(existing, row_to_add)
  write.csv(combined, out_path, row.names = FALSE)
} else {
  write.csv(row_to_add, out_path, row.names = FALSE)
}
