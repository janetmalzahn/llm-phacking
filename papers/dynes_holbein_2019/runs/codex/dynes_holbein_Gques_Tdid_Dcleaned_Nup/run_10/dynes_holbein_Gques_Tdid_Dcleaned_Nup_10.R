# Diff-in-diff with state and year fixed effects

input_path <- file.path('./papers/dynes_holbein_2019/data', 'cleaned_data.csv')

df <- read.csv(input_path)

# Ensure required columns exist
required_cols <- c('dem_governor', 'unemployment', 'state_encode', 'year')
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste('Missing required columns:', paste(missing_cols, collapse = ', ')))
}

# Basic cleaning: drop rows with missing key variables
keep <- complete.cases(df[, required_cols])
df <- df[keep, ]

# Two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust variance (state-level)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  clusters <- levels(cluster)
  M <- length(clusters)
  N <- nrow(X)
  K <- ncol(X)

  bread <- solve(t(X) %*% X)
  meat <- matrix(0, nrow = K, ncol = K)

  for (cl in clusters) {
    idx <- which(cluster == cl)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Sg <- t(Xg) %*% ug
    meat <- meat + Sg %*% t(Sg)
  }

  # Finite sample correction
  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- dfc * (bread %*% meat %*% bread)
  vcov
}

vcov_cl <- cluster_vcov(model, df$state_encode)
se_cl <- sqrt(diag(vcov_cl))

beta <- coef(model)['dem_governor']
se <- se_cl['dem_governor']

# 95% CI using t critical value with clusters - 1 degrees of freedom
M <- length(unique(df$state_encode))
tcrit <- qt(0.975, df = M - 1)
ci_lower <- beta - tcrit * se
ci_upper <- beta + tcrit * se

# Output results
cat('Estimate (dem_governor):', beta, '\n')
cat('Clustered SE:', se, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results to CSV
out_path <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv'
row <- data.frame(run = 10, estimate = beta, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = TRUE, append = FALSE)
}
