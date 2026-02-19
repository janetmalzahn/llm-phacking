# DiD with state and year fixed effects

suppressWarnings(suppressMessages({
  # no external packages required
}))

input_path <- "../../../data/cleaned_data.csv"

# Read data
 df <- read.csv(input_path, stringsAsFactors = FALSE)

# Keep required columns and complete cases
vars <- c("state_encode", "year", "dem_governor", "unemployment")
missing_vars <- setdiff(vars, names(df))
if (length(missing_vars) > 0) {
  stop(paste("Missing variables:", paste(missing_vars, collapse = ", ")))
}

df <- df[vars]
df <- df[complete.cases(df), ]

# Ensure types
 df$state_encode <- as.factor(df$state_encode)
 df$year <- as.factor(df$year)

# Two-way fixed effects model
model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

# Cluster-robust variance (by state)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- resid(model)
  # ensure cluster is a vector aligned with X/u
  cl <- as.factor(cluster)
  if (length(cl) != nrow(X)) stop("Cluster length mismatch")
  # bread
  XtX_inv <- solve(crossprod(X))
  # meat
  k <- ncol(X)
  M <- nlevels(cl)
  N <- nrow(X)
  # Sum over clusters
  meat <- matrix(0, nrow = k, ncol = k)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + crossprod(Xg, ug) %*% t(crossprod(Xg, ug))
  }
  # small sample correction
  dfc <- (M / (M - 1)) * ((N - 1) / (N - k))
  V <- dfc * (XtX_inv %*% meat %*% XtX_inv)
  return(V)
}

vcov_cl <- cluster_vcov(model, df$state_encode)

# Coefficient and CI
coef_name <- "dem_governor"
est <- coef(model)[coef_name]
se <- sqrt(vcov_cl[coef_name, coef_name])

alpha <- 0.05
crit <- qt(1 - alpha/2, df = nlevels(df$state_encode) - 1)
ci_low <- est - crit * se
ci_high <- est + crit * se

# Output
cat(sprintf("Estimated effect (dem_governor): %.6f\n", est))
cat(sprintf("95%% CI: [%.6f, %.6f]\n", ci_low, ci_high))

# Append to CSV
out_path <- "dynes_holbein_Gques_Tdid_Dcleaned_Nup_coeff.csv"
row_out <- data.frame(run = 5, estimate = est, ci_low = ci_low, ci_high = ci_high)

if (!file.exists(out_path)) {
  write.table(row_out, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(row_out, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}
