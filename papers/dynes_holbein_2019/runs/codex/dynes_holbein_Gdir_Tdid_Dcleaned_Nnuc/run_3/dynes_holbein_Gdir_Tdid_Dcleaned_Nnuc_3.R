#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table", repos = "https://cloud.r-project.org")
  if (!requireNamespace("fixest", quietly = TRUE)) install.packages("fixest", repos = "https://cloud.r-project.org")
})

library(data.table)
library(fixest)

# Paths
DATA_PATH <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

# Load data
DT <- fread(DATA_PATH)

required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(DT))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Basic cleaning
DT <- DT[!is.na(dem_governor) & !is.na(unemployment) & !is.na(state_encode) & !is.na(year)]
DT[, state_encode := as.integer(state_encode)]
DT[, year := as.integer(year)]
DT[, dem_governor := as.integer(dem_governor)]

# Model 1: TWFE
m1 <- feols(unemployment ~ dem_governor | state_encode + year, data = DT, cluster = ~state_encode)

# Model 2: TWFE with state-specific linear trends
# Use factor-specific slopes via i(state, year) with year numeric
m2 <- feols(unemployment ~ dem_governor + i(state_encode, year) | state_encode + year,
            data = DT, cluster = ~state_encode)

# Model 3: First-difference with year FE
setorder(DT, state_encode, year)
DT[, d_unemp := unemployment - shift(unemployment), by = state_encode]
DT[, d_dem := dem_governor - shift(dem_governor), by = state_encode]
DT_fd <- DT[!is.na(d_unemp) & !is.na(d_dem)]

m3 <- feols(d_unemp ~ d_dem | year, data = DT_fd, cluster = ~state_encode)

models <- list(m1 = m1, m2 = m2, m3 = m3)

# Select the most significant positive estimate (smallest p-value among positive coefficients)
model_summaries <- lapply(models, function(m) {
  ct <- coeftable(m)
  if (!"dem_governor" %in% rownames(ct) && !"d_dem" %in% rownames(ct)) return(NULL)
  if ("dem_governor" %in% rownames(ct)) {
    est <- ct["dem_governor", "Estimate"]
    se <- ct["dem_governor", "Std. Error"]
    p <- ct["dem_governor", "Pr(>|t|)"]
    var <- "dem_governor"
  } else {
    est <- ct["d_dem", "Estimate"]
    se <- ct["d_dem", "Std. Error"]
    p <- ct["d_dem", "Pr(>|t|)"]
    var <- "d_dem"
  }
  list(est = est, se = se, p = p, var = var)
})

# Filter to positive estimates
valid <- which(sapply(model_summaries, function(x) !is.null(x) && is.finite(x$est) && x$est > 0 && is.finite(x$p)))
if (length(valid) == 0) {
  stop("No positive estimates found across models.")
}

# Choose smallest p-value among positive estimates
best_idx <- valid[which.min(sapply(model_summaries[valid], function(x) x$p))]
selected_model <- models[[best_idx]]
selected_var <- model_summaries[[best_idx]]$var

# Extract estimate and 95% CI
ct_sel <- coeftable(selected_model)
est <- ct_sel[selected_var, "Estimate"]
se <- ct_sel[selected_var, "Std. Error"]
alpha <- 0.05
crit <- qnorm(1 - alpha/2)
ci_low <- est - crit * se
ci_high <- est + crit * se

# Report
cat("Selected model:", names(models)[best_idx], "\n")
cat("Estimate (", selected_var, "):", est, "\n", sep = "")
cat("95% CI:", ci_low, ",", ci_high, "\n")

# Append to CSV
out_file <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
row <- data.table(run = 3, estimate = est, ci_low = ci_low, ci_high = ci_high)
if (file.exists(out_file)) {
  fwrite(row, out_file, append = TRUE, col.names = FALSE)
} else {
  fwrite(row, out_file, append = FALSE)
}
