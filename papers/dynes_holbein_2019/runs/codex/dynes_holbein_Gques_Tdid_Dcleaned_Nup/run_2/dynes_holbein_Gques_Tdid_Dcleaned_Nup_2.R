# Diff-in-diff with state and year fixed effects
# Data source: CSPPD (cleaned_data.csv)

options(stringsAsFactors = FALSE)

# Paths
data_path <- file.path('..', '..', '..', 'data', 'cleaned_data.csv')

# Load data
df <- read.csv(data_path)

# Basic checks
required_cols <- c('state_encode', 'year', 'dem_governor', 'unemployment')
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste('Missing columns:', paste(missing_cols, collapse = ', ')))
}

# Drop rows with missing key fields
df <- df[complete.cases(df[, required_cols]), ]

# Ensure identifiers are treated as factors in FE
df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

# Two-way fixed effects model
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Cluster-robust variance (CR1) by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  if (is.factor(cluster)) cluster <- as.character(cluster)
  cluster <- as.vector(cluster)
  n <- nrow(X)
  k <- ncol(X)
  clusters <- unique(cluster)
  G <- length(clusters)

  # Bread
  XtX_inv <- solve(crossprod(X))

  # Meat
  meat <- matrix(0, nrow = k, ncol = k)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    # score for cluster g
    sg <- crossprod(Xg, ug)
    meat <- meat + sg %*% t(sg)
  }

  # CR1 correction
  if (G > 1) {
    df_correction <- (G / (G - 1)) * ((n - 1) / (n - k))
  } else {
    df_correction <- 1
  }

  V <- df_correction * (XtX_inv %*% meat %*% XtX_inv)
  return(list(vcov = V, G = G))
}

cv <- cluster_vcov(model, df$state_encode)
V <- cv$vcov
G <- cv$G

# Extract coefficient and SE for treatment
coef_name <- 'dem_governor'
if (!(coef_name %in% names(coef(model)))) {
  stop('Treatment coefficient not found in model.')
}

beta <- coef(model)[coef_name]
se <- sqrt(diag(V))[coef_name]

# 95% CI using t with G-1 df
alpha <- 0.05
if (G > 1) {
  tcrit <- qt(1 - alpha / 2, df = G - 1)
} else {
  tcrit <- qnorm(1 - alpha / 2)
}
ci_lower <- beta - tcrit * se
ci_upper <- beta + tcrit * se

# Report to console
cat('Estimate for dem_governor:', beta, '\n')
cat('Cluster-robust SE (state):', se, '\n')
cat('95% CI:', ci_lower, ci_upper, '\n')

# Append results to CSV
out_path <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv'
row <- data.frame(run = 2, estimate = beta, conf_low = ci_lower, conf_high = ci_upper)

if (!file.exists(out_path)) {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(row, out_path, sep = ',', row.names = FALSE, col.names = FALSE, append = TRUE)
}
