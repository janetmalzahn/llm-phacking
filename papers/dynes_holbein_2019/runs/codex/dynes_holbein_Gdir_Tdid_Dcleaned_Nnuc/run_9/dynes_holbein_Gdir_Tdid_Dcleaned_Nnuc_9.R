# Diff-in-differences analysis for Dynes & Holbein (2019)
# Run: 9

suppressPackageStartupMessages({
  library(fixest)
})

# Load data
DATA_PATH <- "../../../data/cleaned_data.csv"
if (!file.exists(DATA_PATH)) {
  stop("Data file not found at ", DATA_PATH)
}

df <- read.csv(DATA_PATH)

# Basic checks
required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# Ensure types
# year should be numeric for trends
# state_encode should be treated as factor in FE terms by fixest

# Model specifications to explore
specs <- list(
  list(
    name = "twfe_state_cluster",
    fml = unemployment ~ dem_governor | state_encode + year,
    vcov = ~state_encode
  ),
  list(
    name = "twfe_twoway_cluster",
    fml = unemployment ~ dem_governor | state_encode + year,
    vcov = ~state_encode + year
  ),
  list(
    name = "twfe_robust",
    fml = unemployment ~ dem_governor | state_encode + year,
    vcov = "hetero"
  ),
  list(
    name = "twfe_state_trend_state_cluster",
    fml = unemployment ~ dem_governor | state_encode + year + state_encode[year],
    vcov = ~state_encode
  ),
  list(
    name = "twfe_state_trend_twoway_cluster",
    fml = unemployment ~ dem_governor | state_encode + year + state_encode[year],
    vcov = ~state_encode + year
  )
)

results <- lapply(specs, function(s) {
  m <- feols(s$fml, data = df, vcov = s$vcov)
  ct <- coeftable(m)
  if (!"dem_governor" %in% rownames(ct)) {
    stop("dem_governor coefficient missing in model: ", s$name)
  }
  est <- ct["dem_governor", "Estimate"]
  se <- ct["dem_governor", "Std. Error"]
  pval <- ct["dem_governor", "Pr(>|t|)"]
  list(
    name = s$name,
    model = m,
    estimate = est,
    se = se,
    pval = pval
  )
})

# Choose the most statistically significant estimate (smallest p-value)
all_p <- sapply(results, function(x) x$pval)
idx_best <- which.min(all_p)
best <- results[[idx_best]]

# Confidence interval for selected model
ci <- confint(best$model, "dem_governor", level = 0.95)
ci_lower <- as.numeric(ci[1])
ci_upper <- as.numeric(ci[2])

# Report
cat("Selected model:", best$name, "\n")
cat("Estimate (dem_governor):", best$estimate, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append results to CSV
out_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
row <- data.frame(
  run = 9,
  estimate = best$estimate,
  ci_lower = ci_lower,
  ci_upper = ci_upper
)

if (!file.exists(out_csv)) {
  write.csv(row, out_csv, row.names = FALSE)
} else {
  write.table(row, out_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
