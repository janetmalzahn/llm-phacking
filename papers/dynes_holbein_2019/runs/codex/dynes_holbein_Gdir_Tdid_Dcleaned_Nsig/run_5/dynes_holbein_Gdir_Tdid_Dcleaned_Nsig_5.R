# Difference-in-differences with state and year fixed effects
# Data source: CSPPD cleaned data

options(stringsAsFactors = FALSE)

# Paths
input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"
output_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"

# Load data
if (!file.exists(input_path)) {
  stop(paste("Input file not found:", input_path))
}

df <- read.csv(input_path)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Fit DID model with state and year fixed effects
model <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust variance (CR1) by state
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  G <- nlevels(cluster)
  n <- nrow(X)
  k <- ncol(X)

  meat <- matrix(0, k, k)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Xugu <- t(Xg) %*% ug
    meat <- meat + Xugu %*% t(Xugu)
  }

  bread <- solve(t(X) %*% X)
  vcov <- bread %*% meat %*% bread
  # Finite sample correction (CR1)
  vcov <- vcov * (G / (G - 1)) * ((n - 1) / (n - k))

  list(vcov = vcov, G = G, n = n, k = k)
}

cl <- cluster_vcov(model, df$state_encode)
vcov_cl <- cl$vcov
G <- cl$G

coef_name <- "dem_governor"
if (!(coef_name %in% names(coef(model)))) {
  stop("Target coefficient not found in model.")
}

est <- coef(model)[coef_name]
se <- sqrt(diag(vcov_cl))[coef_name]

# t critical value with cluster degrees of freedom
alpha <- 0.05
crit <- qt(1 - alpha/2, df = G - 1)
ci_low <- est - crit * se
ci_high <- est + crit * se

# Report results
cat("Target coefficient (dem_governor):", est, "\n")
cat("95% CI:", ci_low, ci_high, "\n")
cat("Clusters (states):", G, "\n")

# Append results to CSV
out_row <- data.frame(
  run = 5,
  estimate = est,
  ci_low = ci_low,
  ci_high = ci_high
)

if (!file.exists(output_csv)) {
  write.table(out_row, output_csv, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE)
} else {
  write.table(out_row, output_csv, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
