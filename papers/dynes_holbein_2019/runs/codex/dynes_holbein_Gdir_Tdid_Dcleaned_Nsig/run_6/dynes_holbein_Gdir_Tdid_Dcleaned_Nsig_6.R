# DiD with state and year fixed effects

# Load data
in_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(in_path)

# Basic checks for required columns
req <- c("state_encode", "year", "dem_governor", "unemployment")
missing <- setdiff(req, names(df))
if (length(missing) > 0) {
  stop(paste("Missing columns:", paste(missing, collapse = ", ")))
}

# Fit DiD model with state and year fixed effects
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust variance (CR0) by state
cluster_vcov <- function(model, cluster) {
  # cluster: vector of cluster ids aligned with model data
  X <- model.matrix(model)
  u <- resid(model)
  cl <- as.factor(cluster)
  k <- ncol(X)
  # meat
  meat <- matrix(0, k, k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }
  # bread
  bread <- solve(t(X) %*% X)
  vcov <- bread %*% meat %*% bread
  return(vcov)
}

vcov_cl <- cluster_vcov(model, df$state_encode)

# Extract coefficient and clustered SE
beta <- coef(model)["dem_governor"]
se <- sqrt(vcov_cl["dem_governor", "dem_governor"])

# 95% CI
crit <- 1.96
ci_low <- beta - crit * se
ci_high <- beta + crit * se

# Output to CSV (append)
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

row <- data.frame(run = 6, estimate = beta, ci_low = ci_low, ci_high = ci_high)

if (file.exists(out_path)) {
  existing <- read.csv(out_path)
  out <- rbind(existing, row)
  write.csv(out, out_path, row.names = FALSE)
} else {
  write.csv(row, out_path, row.names = FALSE)
}

# Print estimate and CI
cat("dem_governor estimate:", beta, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
