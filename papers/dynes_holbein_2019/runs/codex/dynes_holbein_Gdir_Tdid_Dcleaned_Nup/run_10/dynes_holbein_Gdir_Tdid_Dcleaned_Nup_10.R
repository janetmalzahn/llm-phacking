# DiD with state and year fixed effects, cluster-robust SE by state

input_path <- "../../../data/cleaned_data.csv"

# Read data
d <- read.csv(input_path)

# Ensure required columns exist
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

# Fit two-way fixed effects model
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = d)

# Cluster-robust (CR1) variance-covariance by state
cluster_vcov_cr1 <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  cluster <- as.factor(cluster)
  n <- nrow(X)
  k <- ncol(X)
  G <- length(levels(cluster))
  
  # Bread
  bread <- solve(t(X) %*% X)
  
  # Meat
  meat <- matrix(0, nrow = k, ncol = k)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- matrix(u[idx], ncol = 1)
    meat <- meat + t(Xg) %*% ug %*% t(ug) %*% Xg
  }
  
  # CR1 finite-sample correction
  scale <- (G / (G - 1)) * ((n - 1) / (n - k))
  vcov <- scale * (bread %*% meat %*% bread)
  return(vcov)
}

vcov_cr1 <- cluster_vcov_cr1(model, d$state_encode)
se_cr1 <- sqrt(diag(vcov_cr1))

# Extract coefficient and compute 95% CI
coef_name <- "dem_governor"
if (!(coef_name %in% names(coef(model)))) {
  stop("Coefficient dem_governor not found in model.")
}

beta <- coef(model)[coef_name]
se <- se_cr1[coef_name]
G <- length(unique(d$state_encode))
df <- G - 1
alpha <- 0.05
crit <- qt(1 - alpha / 2, df = df)

ci_lower <- beta - crit * se
ci_upper <- beta + crit * se

# Write output CSV (append or create)
output_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(run = 10, estimate = beta, ci_lower = ci_lower, ci_upper = ci_upper)

if (file.exists(output_csv)) {
  write.table(row_out, file = output_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(row_out, file = output_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
}

# Print key results to console
cat("Estimate (dem_governor):", beta, "\n")
cat("95% CI:", ci_lower, "to", ci_upper, "\n")
