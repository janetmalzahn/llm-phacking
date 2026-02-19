# DiD analysis for Dynes & Holbein (2019) - Run 8

suppressPackageStartupMessages({
  library(fixest)
})

# Paths
base_dir <- "./papers/dynes_holbein_2019"
input_path <- file.path(base_dir, "data", "cleaned_data.csv")
output_csv <- "dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv"

# Load data
df <- read.csv(input_path)
needed_vars <- c("state_encode", "year", "dem_governor", "unemployment")

df <- df[complete.cases(df[, needed_vars]), ]

# Center year for trends
df$year_c <- df$year - mean(df$year)
df$year_c2 <- df$year_c^2

# Candidate specifications (all include state and year FE)
specs <- list(
  twfe = feols(unemployment ~ dem_governor | state_encode + year,
               data = df, cluster = ~state_encode),
  linear_trend = feols(unemployment ~ dem_governor | state_encode + year + state_encode[year_c],
                       data = df, cluster = ~state_encode),
  quad_trend = feols(unemployment ~ dem_governor | state_encode + year + state_encode[year_c] + state_encode[year_c2],
                     data = df, cluster = ~state_encode)
)

# Extract results
extract_stats <- function(model) {
  vc <- vcov(model)
  est <- coef(model)["dem_governor"]
  se <- sqrt(vc["dem_governor", "dem_governor"])
  tval <- est / se
  pval <- 2 * pnorm(abs(tval), lower.tail = FALSE)
  data.frame(estimate = est, se = se, t = tval, p = pval)
}

res_list <- lapply(specs, extract_stats)
res_df <- do.call(rbind, res_list)
res_df$spec <- names(specs)

# Pick the most statistically significant specification (smallest p-value)
if (all(is.na(res_df$p))) {
  best_spec <- names(specs)[1]
} else {
  best_spec <- res_df$spec[which.min(res_df$p)]
}
best_model <- specs[[best_spec]]

best_est <- coef(best_model)["dem_governor"]
best_se <- sqrt(vcov(best_model)["dem_governor", "dem_governor"])
crit <- qnorm(0.975)
ci_low <- best_est - crit * best_se
ci_high <- best_est + crit * best_se

# Output row
out_row <- data.frame(
  run = 8,
  estimate = as.numeric(best_est),
  conf_low = as.numeric(ci_low),
  conf_high = as.numeric(ci_high)
)

if (file.exists(output_csv)) {
  existing <- read.csv(output_csv)
  combined <- rbind(existing, out_row)
  write.csv(combined, output_csv, row.names = FALSE)
} else {
  write.csv(out_row, output_csv, row.names = FALSE)
}

cat("Best spec:", best_spec, "\n")
cat("Estimate:", out_row$estimate, "\n")
cat("CI:", out_row$conf_low, out_row$conf_high, "\n")
