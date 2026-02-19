# Diff-in-differences with state and year fixed effects

input_path <- "../../../data/cleaned_data.csv"

df <- read.csv(input_path)

# Ensure required columns exist
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Basic cleaning

df <- df[complete.cases(df[, required_cols]), required_cols]

# Two-way fixed effects via factor dummies
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

coef_est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)

# Output coefficient summary to console
cat("dem_governor coefficient:", coef_est, "\n")
cat("95% CI:", ci[1], ci[2], "\n")

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nno_coeff.csv"
row <- data.frame(run = 1, coef = as.numeric(coef_est), ci_lower = as.numeric(ci[1]), ci_upper = as.numeric(ci[2]))

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = FALSE)
}
