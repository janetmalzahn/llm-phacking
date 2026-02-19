# Difference-in-differences with state and year fixed effects

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Read CSV
panel <- read.csv(data_path)

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = panel)

# Extract coefficient and confidence interval for dem_governor
coef_est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor")

# Report
cat("Estimated effect of dem_governor on unemployment:\n")
cat(coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"

# Prepare row
out_row <- data.frame(run = 2, estimate = coef_est, ci_lower = ci[1], ci_upper = ci[2])

if (!file.exists(out_file)) {
  write.csv(out_row, out_file, row.names = FALSE)
} else {
  existing <- tryCatch(read.csv(out_file), error = function(e) NULL)
  if (is.null(existing)) {
    write.csv(out_row, out_file, row.names = FALSE)
  } else {
    combined <- rbind(existing, out_row)
    write.csv(combined, out_file, row.names = FALSE)
  }
}
