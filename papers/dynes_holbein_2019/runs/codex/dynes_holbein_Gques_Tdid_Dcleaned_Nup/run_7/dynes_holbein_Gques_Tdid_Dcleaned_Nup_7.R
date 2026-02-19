# Difference-in-differences with state and year fixed effects

suppressWarnings({
  suppressPackageStartupMessages({
    if (!requireNamespace("fixest", quietly = TRUE)) {
      install.packages("fixest", repos = "https://cloud.r-project.org")
    }
    if (!requireNamespace("sandwich", quietly = TRUE)) {
      install.packages("sandwich", repos = "https://cloud.r-project.org")
    }
    if (!requireNamespace("lmtest", quietly = TRUE)) {
      install.packages("lmtest", repos = "https://cloud.r-project.org")
    }
  })
})

library(fixest)
library(sandwich)
library(lmtest)

# Load data
data_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")

df <- read.csv(data_path)

# Ensure expected columns are present
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Fit DID model with state and year fixed effects
model <- feols(unemployment ~ dem_governor | state_encode + year, data = df, cluster = ~state_encode)

coef_est <- coef(model)["dem_governor"]
ci <- confint(model, "dem_governor", level = 0.95)
ci_low <- ci[1, 1]
ci_high <- ci[1, 2]

# Append results to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"

if (!file.exists(out_path)) {
  write.table(
    data.frame(run = 7, estimate = coef_est, conf_low = ci_low, conf_high = ci_high),
    file = out_path,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE
  )
} else {
  write.table(
    data.frame(run = 7, estimate = coef_est, conf_low = ci_low, conf_high = ci_high),
    file = out_path,
    sep = ",",
    row.names = FALSE,
    col.names = FALSE,
    append = TRUE
  )
}

# Print results
cat("dem_governor coefficient:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
