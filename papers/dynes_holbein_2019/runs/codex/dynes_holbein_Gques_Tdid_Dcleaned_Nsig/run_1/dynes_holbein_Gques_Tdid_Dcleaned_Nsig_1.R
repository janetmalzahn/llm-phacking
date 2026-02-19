# Difference-in-differences with state and year fixed effects
# Data: CSPPD cleaned_data.csv

# Load data
data_path <- file.path("./papers/dynes_holbein_2019/data", "cleaned_data.csv")

df <- read.csv(data_path)

# Ensure key variables exist
required_vars <- c("state_encode", "year", "dem_governor", "unemployment")
missing_vars <- setdiff(required_vars, names(df))
if (length(missing_vars) > 0) {
  stop(paste("Missing variables:", paste(missing_vars, collapse = ", ")))
}

# Drop rows with missing values in required vars
df <- df[complete.cases(df[, required_vars]), ]

# Fixed effects regression
fit <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust variance (state-level clustering) using base R
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  G <- nlevels(cluster)
  N <- nrow(X)
  K <- ncol(X)
  # Bread
  XtX_inv <- solve(crossprod(X))
  # Meat
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in levels(cluster)) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + crossprod(Xg, ug) %*% t(crossprod(Xg, ug))
  }
  # Finite sample adjustment
  adj <- (G / (G - 1)) * ((N - 1) / (N - K))
  V <- adj * (XtX_inv %*% meat %*% XtX_inv)
  V
}

V_hat <- cluster_vcov(fit, df$state_encode)

# Extract coefficient and CI for dem_governor
coef_name <- "dem_governor"
if (!(coef_name %in% names(coef(fit)))) {
  stop("Coefficient not found: dem_governor")
}

est <- coef(fit)[coef_name]
se <- sqrt(diag(V_hat))[coef_name]

# Use t critical value with df = G - 1
G <- length(unique(df$state_encode))
df_t <- G - 1
alpha <- 0.05
crit <- qt(1 - alpha/2, df = df_t)

ci_lower <- est - crit * se
ci_upper <- est + crit * se

# Write outputs
out_row <- data.frame(id = 1, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)

out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nsig_coeff.csv"
if (!file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Print target coefficient for visibility
cat("dem_governor coefficient:", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")
