# RDD analysis for Thompson 2020 data

# Paths
data_candidates <- c(
  './papers/thompson_2020/data/thompson_2020_data.csv',
  './papers/thompson_2020/data/thompson_2020_clean_clear_data.csv'
)

data_path <- data_candidates[file.exists(data_candidates)][1]
if (is.na(data_path) || data_path == '') {
  stop('No data file found in expected locations.')
}

df <- read.csv(data_path)

# Extract variables using exact column indexing to avoid partial matching
if (!('vote_share' %in% names(df))) stop('Missing vote_share column')
if (!('share_detained_sheriff' %in% names(df))) stop('Missing share_detained_sheriff column')

x <- df[['vote_share']]
y <- df[['share_detained_sheriff']]

# Drop missing values
ok <- !is.na(x) & !is.na(y)
x <- x[ok]
y <- y[ok]

# Run RDD using rdrobust
if (!requireNamespace('rdrobust', quietly = TRUE)) {
  stop('Package rdrobust is required but not installed.')
}

rd <- rdrobust::rdrobust(y, x, c = 0)

coef <- as.numeric(rd$coef[1])
ci_low <- as.numeric(rd$ci[1, 1])
ci_high <- as.numeric(rd$ci[1, 2])

# Save coefficient row
out_path <- 'thompson_Gdir_Trdd_Dcleaned_Nno_coeff.csv'
row <- data.frame(
  run_id = 2,
  coef = coef,
  ci_lower = ci_low,
  ci_upper = ci_high
)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = TRUE)
}

# Print results
cat('RDD estimate (Democratic sheriff effect):', coef, '\n')
cat('95% CI:', ci_low, ci_high, '\n')
