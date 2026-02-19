# DID analysis: state and year fixed effects, cluster by state

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

d <- read.csv(input_path)

# Ensure required columns exist
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Two-way fixed effects model
# Prefer fixest if available (efficient + clustered SE)
use_fixest <- requireNamespace("fixest", quietly = TRUE)

if (use_fixest) {
  m <- fixest::feols(unemployment ~ dem_governor | state_encode + year, data = d, cluster = "state_encode")
  coef_est <- as.numeric(stats::coef(m)["dem_governor"])
  ci <- stats::confint(m, parm = "dem_governor", level = 0.95)
  ci_low <- as.numeric(ci[1])
  ci_high <- as.numeric(ci[2])
} else {
  # Fallback to lm + clustered SE via sandwich/lmtest if available
  m <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)

  if (!requireNamespace("sandwich", quietly = TRUE) || !requireNamespace("lmtest", quietly = TRUE)) {
    stop("Required packages not available: fixest or (sandwich + lmtest) for clustered SEs.")
  }

  vcov_cl <- sandwich::vcovCL(m, cluster = d$state_encode, type = "HC1")
  ct <- lmtest::coeftest(m, vcov. = vcov_cl)
  coef_est <- as.numeric(ct["dem_governor", "Estimate"])
  se_est <- as.numeric(ct["dem_governor", "Std. Error"])

  # 95% CI with normal approximation
  ci_low <- coef_est - 1.96 * se_est
  ci_high <- coef_est + 1.96 * se_est
}

# Append results
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

new_row <- data.frame(
  run = 7,
  coef = coef_est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (file.exists(out_path)) {
  write.table(new_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(new_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print estimates to console
print(new_row)
