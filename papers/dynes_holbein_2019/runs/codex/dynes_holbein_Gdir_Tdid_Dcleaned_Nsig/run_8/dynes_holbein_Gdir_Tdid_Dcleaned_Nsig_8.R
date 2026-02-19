# DID with state and year fixed effects, clustered SEs by state

input_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

needed_cols <- c("state_encode", "year", "dem_governor", "unemployment")

df <- read.csv(input_path, stringsAsFactors = FALSE)

missing_cols <- setdiff(needed_cols, names(df))
if (length(missing_cols) > 0) {
  stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
}

df <- df[needed_cols]

df$dem_governor <- as.numeric(df$dem_governor)

df <- df[!is.na(df$state_encode) & !is.na(df$year) & !is.na(df$dem_governor) & !is.na(df$unemployment), ]

df$state_encode <- as.factor(df$state_encode)
df$year <- as.factor(df$year)

model <- lm(unemployment ~ dem_governor + state_encode + year, data = df)

cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cl <- as.factor(cluster)
  k <- ncol(X)
  meat <- matrix(0, nrow = k, ncol = k)

  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %*% t(ug)) %*% Xg
  }

  XtX_inv <- solve(t(X) %*% X)
  vcov <- XtX_inv %*% meat %*% XtX_inv
  return(vcov)
}

vcov_cl <- cluster_vcov(model, df$state_encode)

coef_est <- unname(coef(model)["dem_governor"])
var_est <- unname(vcov_cl["dem_governor", "dem_governor"])
se_est <- sqrt(var_est)

n_clusters <- length(levels(df$state_encode))
df_t <- n_clusters - 1
crit <- qt(0.975, df = df_t)

ci_low <- coef_est - crit * se_est
ci_high <- coef_est + crit * se_est

out_row <- data.frame(
  run = 8,
  estimate = coef_est,
  conf_low = ci_low,
  conf_high = ci_high
)

out_path <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nsig_coeff.csv"
if (!file.exists(out_path)) {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = TRUE)
} else {
  write.table(out_row, out_path, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE)
}

cat("Estimated coefficient (dem_governor):", coef_est, "\n")
cat("95% CI:", ci_low, "to", ci_high, "\n")
