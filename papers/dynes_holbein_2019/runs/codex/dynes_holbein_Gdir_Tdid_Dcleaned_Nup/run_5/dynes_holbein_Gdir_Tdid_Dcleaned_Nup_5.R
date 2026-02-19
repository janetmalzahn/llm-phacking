# DID with state and year fixed effects

cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.vector(cluster)
  clusters <- unique(cluster)
  M <- length(clusters)
  N <- length(u)
  K <- ncol(X)

  if (M <= 1) {
    stop("Need at least 2 clusters for cluster-robust variance.")
  }

  bread <- solve(crossprod(X))
  meat <- matrix(0, K, K)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    xu <- crossprod(Xg, ug)
    meat <- meat + xu %*% t(xu)
  }

  dfc <- (M / (M - 1)) * ((N - 1) / (N - K))
  bread %*% meat %*% bread * dfc
}

# Load data
in_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

d <- read.csv(in_path)

# Ensure needed columns exist
needed <- c("state_encode", "year", "dem_governor", "unemployment")
missing <- setdiff(needed, names(d))
if (length(missing) > 0) {
  stop(paste("Missing columns:", paste(missing, collapse = ", ")))
}

# Drop rows with missing key variables
keep <- complete.cases(d[, needed])
 d <- d[keep, ]

# Fit DID with state and year fixed effects
mod <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)

# Cluster-robust SE at state level
vcov_cl <- cluster_vcov(mod, d$state_encode)
se <- sqrt(diag(vcov_cl))

coef_name <- "dem_governor"
if (!coef_name %in% names(coef(mod))) {
  stop("Coefficient dem_governor not found in model.")
}

beta <- coef(mod)[coef_name]
se_beta <- se[coef_name]

G <- length(unique(d$state_encode))
alpha <- 0.05
t_crit <- qt(1 - alpha / 2, df = G - 1)

ci_low <- beta - t_crit * se_beta
ci_high <- beta + t_crit * se_beta

# Output coefficient and CI
cat(sprintf("dem_governor coef: %.6f\n", beta))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append results to CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"

row <- data.frame(run = 5, estimate = beta, ci_lower = ci_low, ci_upper = ci_high)

if (!file.exists(out_path)) {
  write.csv(row, out_path, row.names = FALSE)
} else {
  existing <- read.csv(out_path)
  combined <- rbind(existing, row)
  write.csv(combined, out_path, row.names = FALSE)
}
