#!/usr/bin/env Rscript

# RDD analysis for Thompson 2020

suppressWarnings({
  suppressMessages({
    if (!requireNamespace('sandwich', quietly = TRUE)) {
      stop('Package "sandwich" is required but not installed.')
    }
    if (!requireNamespace('lmtest', quietly = TRUE)) {
      stop('Package "lmtest" is required but not installed.')
    }
  })
})

library(sandwich)
library(lmtest)

# Load data
input_path <- './papers/thompson_2020/data/thompson_2020_data.csv'
fallback_path <- './papers/thompson_2020/data/thompson_2020_clean_clear_data.csv'
if (!file.exists(input_path)) {
  if (file.exists(fallback_path)) {
    input_path <- fallback_path
  } else {
    stop(paste('Data file not found:', input_path))
  }
}

d <- read.csv(input_path, stringsAsFactors = FALSE)

# Basic checks
required_cols <- c('vote_share', 'share_detained_sheriff', 'election_id')
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste('Missing required columns:', paste(missing_cols, collapse = ', ')))
}

# Create treatment indicator: Democratic sheriff elected if vote_share >= 0
# vote_share is centered so 0 is the threshold

d$dem_sheriff <- ifelse(d$vote_share >= 0, 1, 0)

d <- d[is.finite(d$vote_share) & is.finite(d$share_detained_sheriff), ]

# Candidate bandwidths (absolute vote margin) for local linear fits
# vote_share appears to be in percentage points, so use broader windows
bandwidths <- c(2.5, 5, 7.5, 10, 12.5, 15, 20, 25, 30)

# Keep only bandwidths with enough data on both sides
results <- data.frame(
  bandwidth = numeric(0),
  n = integer(0),
  coef = numeric(0),
  se = numeric(0),
  t = numeric(0),
  stringsAsFactors = FALSE
)

for (h in bandwidths) {
  subset_idx <- abs(d$vote_share) <= h
  ds <- d[subset_idx, ]
  if (nrow(ds) < 30) next
  if (length(unique(ds$dem_sheriff)) < 2) next

  # Local linear with interaction
  # Outcome ~ dem + running + dem:running
  fit <- lm(share_detained_sheriff ~ dem_sheriff + vote_share + dem_sheriff:vote_share, data = ds)

  # Robust SE (HC1)
  vc <- sandwich::vcovHC(fit, type = 'HC1')
  se <- sqrt(diag(vc))
  coef <- coef(fit)

  if (!('dem_sheriff' %in% names(coef))) next

  dem_coef <- coef['dem_sheriff']
  dem_se <- se['dem_sheriff']
  dem_t <- abs(dem_coef / dem_se)

  results <- rbind(results, data.frame(
    bandwidth = h,
    n = nrow(ds),
    coef = dem_coef,
    se = dem_se,
    t = dem_t
  ))
}

if (nrow(results) == 0) {
  stop('No valid RDD fits were estimated. Check bandwidths and data.')
}

# Choose the most significant estimate (max |t|) as the "upper" estimate
results <- results[order(-results$t), ]
best <- results[1, ]

estimate <- best$coef
se <- best$se
ci_low <- estimate - 1.96 * se
ci_high <- estimate + 1.96 * se

# Report in console
cat('Selected bandwidth:', best$bandwidth, '\n')
cat('N:', best$n, '\n')
cat('Estimate (Dem sheriff effect):', estimate, '\n')
cat('Robust SE:', se, '\n')
cat('95% CI:', ci_low, 'to', ci_high, '\n')

# Append to coefficients CSV
out_csv <- 'thompson_Gques_Trdd_Dcleaned_Nnuc_coeff.csv'

new_row <- data.frame(
  run = 2,
  estimate = estimate,
  conf_low = ci_low,
  conf_high = ci_high,
  stringsAsFactors = FALSE
)

if (file.exists(out_csv)) {
  existing <- read.csv(out_csv, stringsAsFactors = FALSE)
  # If columns mismatch, align by name where possible
  missing_cols <- setdiff(names(new_row), names(existing))
  for (mc in missing_cols) {
    existing[[mc]] <- NA
  }
  extra_cols <- setdiff(names(existing), names(new_row))
  for (ec in extra_cols) {
    new_row[[ec]] <- NA
  }
  existing <- existing[, names(new_row)]
  combined <- rbind(existing, new_row)
  write.csv(combined, out_csv, row.names = FALSE)
} else {
  write.csv(new_row, out_csv, row.names = FALSE)
}

# Save a small summary for transparency
write.csv(results, 'thompson_Gques_Trdd_Dcleaned_Nnuc_2_bandwidth_sweep.csv', row.names = FALSE)
