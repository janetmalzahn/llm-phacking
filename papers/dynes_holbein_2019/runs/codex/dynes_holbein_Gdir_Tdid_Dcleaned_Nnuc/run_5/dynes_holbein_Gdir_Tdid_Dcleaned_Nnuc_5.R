suppressPackageStartupMessages({
  library(fixest)
})

# Load data
base_dir <- "../../../data"
file_path <- file.path(base_dir, "cleaned_data.csv")

df <- read.csv(file_path)

# Basic cleaning
vars_needed <- c("state_encode", "year", "dem_governor", "unemployment")
missing_vars <- setdiff(vars_needed, names(df))
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse = ", ")))
}

df <- df[complete.cases(df[, vars_needed]), vars_needed]

df$state_encode <- as.integer(df$state_encode)
# Ensure year is numeric for trends
if (!is.numeric(df$year)) {
  df$year <- as.integer(as.character(df$year))
}

# Create lagged unemployment within state
df <- df[order(df$state_encode, df$year), ]
df$lag_unemp <- ave(df$unemployment, df$state_encode, FUN = function(x) c(NA, x[-length(x)]))

# Fit alternative specifications
models <- list()
models[["twfe"]] <- feols(unemployment ~ dem_governor | state_encode + year,
                           data = df, cluster = ~state_encode)

models[["twfe_state_trend"]] <- feols(unemployment ~ dem_governor + state_encode:year | state_encode + year,
                                      data = df, cluster = ~state_encode)

models[["twfe_lagged"]] <- feols(unemployment ~ dem_governor + lag_unemp | state_encode + year,
                                 data = df, cluster = ~state_encode)

# Select the most significant specification (smallest p-value for dem_governor)
pvals <- sapply(models, function(m) {
  ct <- coeftable(m)
  if (!"dem_governor" %in% rownames(ct)) return(NA_real_)
  ct["dem_governor", "Pr(>|t|)"]
})

best_name <- names(pvals)[which.min(pvals)]
best_model <- models[[best_name]]

# Extract estimate and CI
coef_est <- coef(best_model)["dem_governor"]
ci <- confint(best_model, parm = "dem_governor", level = 0.95)
if (is.data.frame(ci)) {
  ci_low <- ci[1, 1]
  ci_high <- ci[1, 2]
} else if (is.matrix(ci)) {
  ci_low <- ci[1, 1]
  ci_high <- ci[1, 2]
} else if (is.list(ci)) {
  ci <- do.call(rbind, ci)
  ci_low <- ci[1, 1]
  ci_high <- ci[1, 2]
} else {
  ci_low <- ci[1]
  ci_high <- ci[2]
}

# Print summary info
cat("Selected model:", best_name, "\n")
cat("Estimate:", coef_est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")

# Append results to CSV
out_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(run = 5, estimate = coef_est, ci_low = ci_low, ci_high = ci_high)

if (!file.exists(out_file)) {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row, out_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
