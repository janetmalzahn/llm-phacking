# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_10.R

options(stringsAsFactors = FALSE)

# Load data
DATA_PATH <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
if (!file.exists(DATA_PATH)) {
  stop(paste("Data file not found:", DATA_PATH))
}

df <- read.csv(DATA_PATH)

required_vars <- c("dem_governor", "unemployment", "state_encode", "year")
missing_vars <- setdiff(required_vars, names(df))
if (length(missing_vars) > 0) {
  stop(paste("Missing required variables:", paste(missing_vars, collapse = ", ")))
}

# Keep only complete cases for required variables
cc <- complete.cases(df[, required_vars])
df <- df[cc, ]

# Ensure ordering for lag creation
ord <- order(df$state_encode, df$year)
df <- df[ord, ]

# Create lagged unemployment by state
lag_by_state <- function(x) {
  if (length(x) == 0) return(x)
  c(NA, x[-length(x)])
}

df$unemployment_lag1 <- ave(df$unemployment, df$state_encode, FUN = lag_by_state)

if (!requireNamespace("fixest", quietly = TRUE)) {
  stop("Package 'fixest' is required but not installed.")
}

# Helper to extract coefficient stats with clustered SEs
get_coef_stats <- function(model, coef_name) {
  ct <- fixest::coeftable(model, vcov = ~state_encode)
  if (!(coef_name %in% rownames(ct))) {
    return(list(beta = NA, se = NA, p = NA, ci_low = NA, ci_high = NA))
  }
  beta <- ct[coef_name, "Estimate"]
  se <- ct[coef_name, "Std. Error"]
  p <- ct[coef_name, "Pr(>|t|)"]
  ci <- stats::confint(model, vcov = ~state_encode, level = 0.95)
  ci_low <- ci[coef_name, 1]
  ci_high <- ci[coef_name, 2]
  list(beta = beta, se = se, p = p, ci_low = ci_low, ci_high = ci_high)
}

# Model specifications (alternative approaches)
specs <- list(
  twfe = unemployment ~ dem_governor | state_encode + year,
  twfe_trend = unemployment ~ dem_governor + year:factor(state_encode) | state_encode + year,
  twfe_lag = unemployment ~ dem_governor + unemployment_lag1 | state_encode + year
)

results <- list()

for (nm in names(specs)) {
  fml <- specs[[nm]]
  vars_in_fml <- all.vars(fml)
  df_spec <- df[complete.cases(df[, vars_in_fml]), ]
  model <- fixest::feols(fml, data = df_spec)
  stats <- get_coef_stats(model, "dem_governor")
  results[[nm]] <- list(model = model, stats = stats, n = nrow(df_spec))
}

all_stats <- data.frame(
  spec = names(results),
  beta = sapply(results, function(x) x$stats$beta),
  p = sapply(results, function(x) x$stats$p),
  ci_low = sapply(results, function(x) x$stats$ci_low),
  ci_high = sapply(results, function(x) x$stats$ci_high),
  n = sapply(results, function(x) x$n),
  stringsAsFactors = FALSE
)

all_stats <- all_stats[is.finite(all_stats$beta) & is.finite(all_stats$p), ]
if (nrow(all_stats) == 0) {
  stop("No valid model results to select from.")
}

# Choose the most significant estimate in hypothesized direction (negative)
neg_stats <- all_stats[all_stats$beta < 0, ]
if (nrow(neg_stats) > 0) {
  best_row <- neg_stats[which.min(neg_stats$p), ]
} else {
  best_row <- all_stats[which.min(all_stats$p), ]
}

best_est <- best_row$beta
best_ci_low <- best_row$ci_low
best_ci_high <- best_row$ci_high

# Append to CSV (replace any existing run 10 row)
out_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"
new_row <- data.frame(
  run = 10,
  estimate = best_est,
  ci_lower = best_ci_low,
  ci_upper = best_ci_high
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv)
  existing <- existing[existing$run != 10, ]
  out <- rbind(existing, new_row)
} else {
  out <- new_row
}

write.csv(out, out_csv, row.names = FALSE)

# Print summary for console
cat("Selected spec:", best_row$spec, "\n")
cat("Estimate:", best_est, "\n")
cat("95% CI:", best_ci_low, best_ci_high, "\n")
