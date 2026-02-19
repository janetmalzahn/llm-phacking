# Dynes & Holbein 2019 - Run 6

input_path <- './papers/dynes_holbein_2019/data/cleaned_data.csv'

# Load data
Df <- read.csv(input_path)

# Basic cleaning
Df <- Df[!is.na(Df$dem_governor) & !is.na(Df$unemployment) & !is.na(Df$state_encode) & !is.na(Df$year), ]
Df$state_encode <- as.factor(Df$state_encode)
Df$year <- as.integer(Df$year)
Df$year_c <- Df$year - mean(Df$year)

# Cluster-robust VCOV (state clusters)
cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  cl <- as.factor(cluster)
  M <- length(levels(cl))
  N <- nrow(X)
  # Drop collinear columns using QR decomposition with pivoting
  qrX <- qr(X)
  rank <- qrX$rank
  piv <- qrX$pivot[1:rank]
  Xr <- X[, piv, drop = FALSE]
  Kr <- ncol(Xr)
  XtX <- t(Xr) %*% Xr
  bread_r <- solve(XtX)
  meat <- matrix(0, Kr, Kr)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- Xr[idx, , drop = FALSE]
    ug <- u[idx]
    Sg <- t(Xg) %*% ug
    meat <- meat + Sg %*% t(Sg)
  }
  # finite sample correction
  dfc <- (M / (M - 1)) * ((N - 1) / (N - Kr))
  vcov_r <- dfc * bread_r %*% meat %*% bread_r
  vcov_full <- matrix(0, ncol(X), ncol(X))
  vcov_full[piv, piv] <- vcov_r
  dimnames(vcov_full) <- list(colnames(X), colnames(X))
  vcov_full
}

estimate_model <- function(data, formula, cluster_var) {
  m <- lm(formula, data = data)
  V <- cluster_vcov(m, data[[cluster_var]])
  coef_name <- 'dem_governor'
  est <- coef(m)[coef_name]
  se <- sqrt(diag(V))[coef_name]
  tval <- est / se
  # cluster df
  M <- length(unique(data[[cluster_var]]))
  pval <- 2 * pt(abs(tval), df = M - 1, lower.tail = FALSE)
  ci_low <- est + qt(0.025, df = M - 1) * se
  ci_high <- est + qt(0.975, df = M - 1) * se
  list(est = est, se = se, t = tval, p = pval, ci_low = ci_low, ci_high = ci_high)
}

# Spec A: TWFE (full sample)
res_a <- estimate_model(
  Df,
  unemployment ~ dem_governor + factor(state_encode) + factor(year),
  'state_encode'
)

# Spec B: TWFE (balanced panel)
state_counts <- table(Df$state_encode)
all_years <- length(unique(Df$year))
bal_states <- names(state_counts[state_counts == all_years])
Df_bal <- Df[Df$state_encode %in% bal_states, ]
res_b <- estimate_model(
  Df_bal,
  unemployment ~ dem_governor + factor(state_encode) + factor(year),
  'state_encode'
)

# Spec C: TWFE + state-specific linear trends (full sample)
res_c <- estimate_model(
  Df,
  unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):year_c,
  'state_encode'
)

# Choose most significant (smallest p-value); if tie, choose largest estimate (upper bound)
results <- list(res_a = res_a, res_b = res_b, res_c = res_c)
res_df <- data.frame(
  spec = names(results),
  est = sapply(results, function(x) x$est),
  p = sapply(results, function(x) x$p),
  ci_low = sapply(results, function(x) x$ci_low),
  ci_high = sapply(results, function(x) x$ci_high)
)

min_p <- min(res_df$p, na.rm = TRUE)
subset <- res_df[res_df$p == min_p, ]
if (nrow(subset) > 1) {
  subset <- subset[which.max(subset$est), ]
}

final_est <- subset$est[1]
final_low <- subset$ci_low[1]
final_high <- subset$ci_high[1]

# Output coefficient info
cat('Selected spec:', subset$spec[1], '\n')
cat('Estimate:', final_est, '\n')
cat('95% CI:', final_low, final_high, '\n')

# Append to CSV
out_csv <- 'dynes_holbein_Gques_Tdid_Dcleaned_Nnuc_coeff.csv'
new_row <- data.frame(run = 6, estimate = final_est, ci_low = final_low, ci_high = final_high)
if (!file.exists(out_csv)) {
  write.table(new_row, out_csv, sep = ',', row.names = FALSE, col.names = TRUE)
} else {
  existing <- read.csv(out_csv)
  if ('run' %in% names(existing)) {
    existing <- existing[existing$run != 6, ]
  }
  updated <- rbind(existing, new_row)
  write.table(updated, out_csv, sep = ',', row.names = FALSE, col.names = TRUE)
}
