# RDD analysis for Democratic sheriff effect on detention compliance
suppressWarnings({
  if (!requireNamespace('rdrobust', quietly = TRUE)) {
    stop('Package rdrobust is required but not installed.')
  }
})

# Resolve data path
base_dir <- './papers/thompson_2020/data'
path_candidates <- c(
  file.path(base_dir, 'thompson_2020_data.csv'),
  file.path(base_dir, 'thompson_2020_clean_clear_data.csv')
)

data_path <- path_candidates[file.exists(path_candidates)][1]
if (is.na(data_path)) {
  stop('No data file found in expected locations.')
}

# Load data
 d <- read.csv(data_path)

# Extract variables
x <- d[['vote_share']]
y <- d[['share_detained_sheriff']]

# Keep complete cases
ok <- is.finite(x) & is.finite(y)
x <- x[ok]
y <- y[ok]

# RDD using local linear regression with rdrobust default bandwidth selection
library(rdrobust)
res <- rdrobust(y, x, c = 0, p = 1)

est <- res[['coef']][1]
ci_lower <- res[['ci']][1, 1]
ci_upper <- res[['ci']][1, 2]

cat('RDD estimate (local linear):', est, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results
out_file <- 'thompson_Gdir_Trdd_Dcleaned_Nsig_coeff.csv'
row_out <- data.frame(run = 5, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)
write.table(row_out, file = out_file, sep = ',', row.names = FALSE,
            col.names = !file.exists(out_file), append = file.exists(out_file))
