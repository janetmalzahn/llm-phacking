# Difference-in-differences with state and year fixed effects
# Data: CSPPD cleaned data

options(stringsAsFactors = FALSE)

input_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")
if (!file.exists(input_path)) {
  stop(paste("Data file not found:", input_path))
}

dat <- read.csv(input_path)

required_cols <- c("dem_governor", "unemployment", "state_encode", "year")
missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Keep relevant columns and drop missing
keep <- dat[, required_cols]
keep <- keep[complete.cases(keep), ]

# Ensure types
keep$dem_governor <- as.numeric(keep$dem_governor)
keep$unemployment <- as.numeric(keep$unemployment)
keep$state_encode <- as.integer(keep$state_encode)
keep$year <- as.integer(keep$year)

# Fit two-way fixed effects model
# Using lm with state and year fixed effects
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = keep)

# Cluster-robust variance (CR1) by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  M <- length(levels(cluster))
  N <- nrow(X)
  K <- ncol(X)

  # Bread
  XtX_inv <- solve(crossprod(X))

  # Meat
  meat <- matrix(0, K, K)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + crossprod(Xg, ug) %*% t(crossprod(Xg, ug))
  }

  # Finite sample correction (CR1)
  df_correction <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcovCR <- df_correction * XtX_inv %*% meat %*% XtX_inv
  return(vcovCR)
}

vcov_cl <- cluster_vcov(model, keep$state_encode)

# Extract coefficient and SE
coef_name <- "dem_governor"
beta <- as.numeric(coef(model)[coef_name])
se <- sqrt(vcov_cl[coef_name, coef_name])

# 95% CI using t with cluster df
G <- length(unique(keep$state_encode))
df <- G - 1
crit <- qt(0.975, df = df)
ci_lower <- beta - crit * se
ci_upper <- beta + crit * se

# Output results
cat(sprintf("Estimated effect of Democratic governor on unemployment: %0.6f\n", beta))
cat(sprintf("95%% CI: [%0.6f, %0.6f]\n", ci_lower, ci_upper))

# Append to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(run = 6, estimate = beta, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  existing <- rbind(existing, row_out)
  write.csv(existing, out_path, row.names = FALSE)
} else {
  write.csv(row_out, out_path, row.names = FALSE)
}

