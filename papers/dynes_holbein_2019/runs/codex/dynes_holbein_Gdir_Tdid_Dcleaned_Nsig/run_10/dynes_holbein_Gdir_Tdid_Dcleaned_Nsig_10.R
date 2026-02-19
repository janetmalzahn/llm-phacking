# Difference-in-differences with state and year fixed effects
# Data: CSPPD cleaned_data.csv

options(stringsAsFactors = FALSE)

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

df <- read.csv(input_path)

required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
}

# Ensure proper types

df$state_encode <- as.integer(df$state_encode)

df$year <- as.integer(df$year)

df$dem_governor <- as.numeric(df$dem_governor)

df$unemployment <- as.numeric(df$unemployment)

# Drop rows with missing values in required columns

df <- df[complete.cases(df[, required_cols]), ]

# DID model with state and year fixed effects

mod <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)

# Cluster-robust variance by state (Arellano/Cameron-Miller)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cluster <- as.factor(cluster)
  clusters <- levels(cluster)
  N <- nrow(X)
  K <- ncol(X)
  M <- length(clusters)
  XtX_inv <- solve(crossprod(X))
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in clusters) {
    idx <- which(cluster == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    Xgu <- crossprod(Xg, ug)
    meat <- meat + Xgu %*% t(Xgu)
  }
  # Finite-sample adjustment
  adj <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcov <- adj * (XtX_inv %*% meat %*% XtX_inv)
  vcov
}

vcov_cl <- cluster_vcov(mod, df$state_encode)

coef_name <- "dem_governor"
if (!(coef_name %in% names(coef(mod)))) {
  stop("dem_governor coefficient not found in model.")
}

est <- coef(mod)[coef_name]
se <- sqrt(diag(vcov_cl))[coef_name]

# Use cluster degrees of freedom (number of clusters - 1)
M <- length(unique(df$state_encode))
df_dof <- M - 1
alpha <- 0.05
t_crit <- qt(1 - alpha / 2, df = df_dof)
ci_lower <- est - t_crit * se
ci_upper <- est + t_crit * se

# Report results
cat("Estimate for dem_governor:", est, "\n")
cat("95% CI:", ci_lower, ci_upper, "\n")

# Append to results CSV
out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
row <- data.frame(run = 10, estimate = est, ci_lower = ci_lower, ci_upper = ci_upper)
if (!file.exists(out_path)) {
  write.csv(row, out_path, row.names = FALSE)
} else {
  existing <- read.csv(out_path)
  combined <- rbind(existing, row)
  write.csv(combined, out_path, row.names = FALSE)
}
