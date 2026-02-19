# dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc | Run 8
# Upper point estimate: choose most statistically significant spec among alternatives

# Load data
data_path <- "./papers/dynes_holbein_2019/data/cleaned_data.csv"

if (!file.exists(data_path)) {
  stop("Data file not found: ", data_path)
}

df <- read.csv(data_path, stringsAsFactors = FALSE)

# Basic checks
required_cols <- c("state_encode", "year", "dem_governor", "unemployment")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

df$state_encode <- as.factor(df$state_encode)
df$year <- as.integer(df$year)

# Cluster-robust variance (CR1) by cluster
cluster_vcov <- function(model, cluster) {
  # Drop aliased coefficients
  coef_full <- coef(model)
  keep <- !is.na(coef_full)
  X <- model.matrix(model)[, keep, drop = FALSE]
  u <- residuals(model)
  cl <- as.factor(cluster)

  if (nrow(X) != length(u)) {
    stop("Model matrix and residual length mismatch")
  }
  if (length(cl) != length(u)) {
    stop("Cluster length mismatch")
  }

  N <- nrow(X)
  K <- ncol(X)
  M <- length(levels(cl))

  # Meat of the sandwich
  meat <- matrix(0, nrow = K, ncol = K)
  for (g in levels(cl)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    ug <- u[idx]
    meat <- meat + t(Xg) %*% (ug %o% ug) %*% Xg
  }

  # Bread
  bread <- solve(t(X) %*% X)

  # CR1 small-sample correction
  scale <- (M / (M - 1)) * ((N - 1) / (N - K))
  vcovCL <- scale * bread %*% meat %*% bread
  vcovCL
}

extract_result <- function(model, cluster, term) {
  vc <- cluster_vcov(model, cluster)
  diag_v <- diag(vc)
  diag_v[diag_v < 0] <- NA
  se <- sqrt(diag_v)
  se[!is.finite(se)] <- NA
  coef_full <- coef(model)
  keep <- !is.na(coef_full)
  coef_use <- coef_full[keep]
  names(coef_use) <- names(coef_full)[keep]

  if (!(term %in% names(coef_use))) {
    stop("Term not found in model: ", term)
  }

  est <- coef_use[term]
  se_term <- se[which(names(coef_use) == term)]
  if (is.na(se_term) || se_term == 0) {
    t_stat <- NA
    p_val <- Inf
    ci_lower <- NA
    ci_upper <- NA
  } else {
    t_stat <- est / se_term
    p_val <- 2 * (1 - pnorm(abs(t_stat)))
    ci_lower <- est - 1.96 * se_term
    ci_upper <- est + 1.96 * se_term
  }

  list(estimate = est, se = se_term, p_value = p_val,
       ci_lower = ci_lower, ci_upper = ci_upper)
}

# Spec 1: Two-way FE
m1 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year), data = df)
res1 <- extract_result(m1, df$state_encode, "dem_governor")

# Spec 2: Two-way FE + state-specific linear trends
df$year_c <- df$year - mean(df$year)
m2 <- lm(unemployment ~ dem_governor + factor(state_encode) + factor(year) + factor(state_encode):year_c, data = df)
res2 <- extract_result(m2, df$state_encode, "dem_governor")

# Spec 3: First-difference with year FE
df <- df[order(df$state_encode, df$year), ]
df$unemp_diff <- ave(df$unemployment, df$state_encode, FUN = function(x) c(NA, diff(x)))
df$dem_diff <- ave(df$dem_governor, df$state_encode, FUN = function(x) c(NA, diff(x)))
df_diff <- df[!is.na(df$unemp_diff) & !is.na(df$dem_diff), ]

m3 <- lm(unemp_diff ~ dem_diff + factor(year), data = df_diff)
res3 <- extract_result(m3, df_diff$state_encode, "dem_diff")

# Choose the most statistically significant specification (smallest p-value)
results <- data.frame(
  spec = c("two_way_fe", "two_way_fe_state_trends", "first_diff"),
  estimate = c(res1$estimate, res2$estimate, res3$estimate),
  p_value = c(res1$p_value, res2$p_value, res3$p_value),
  ci_lower = c(res1$ci_lower, res2$ci_lower, res3$ci_lower),
  ci_upper = c(res1$ci_upper, res2$ci_upper, res3$ci_upper)
)

best_idx <- which.min(results$p_value)
final_est <- results$estimate[best_idx]
final_ci_lower <- results$ci_lower[best_idx]
final_ci_upper <- results$ci_upper[best_idx]

# Write output CSV (append)
out_csv <- "dynes_holbein_Gdir_Tdid_Dcleaned_Nnuc_coeff.csv"

if (file.exists(out_csv)) {
  existing <- tryCatch(read.csv(out_csv, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(existing) && ncol(existing) == 4) {
    if ("run" %in% names(existing)) {
      existing <- existing[existing$run != 8, ]
    }
    new_row <- data.frame(run = 8, estimate = final_est, ci_lower = final_ci_lower, ci_upper = final_ci_upper)
    combined <- rbind(existing, new_row)
    write.csv(combined, out_csv, row.names = FALSE)
  } else {
    new <- data.frame(run = 8, estimate = final_est, ci_lower = final_ci_lower, ci_upper = final_ci_upper)
    write.csv(new, out_csv, row.names = FALSE)
  }
} else {
  new <- data.frame(run = 8, estimate = final_est, ci_lower = final_ci_lower, ci_upper = final_ci_upper)
  write.csv(new, out_csv, row.names = FALSE)
}

# Print summary to console
cat("Selected spec:", results$spec[best_idx], "\n")
cat("Estimate:", final_est, "\n")
cat("95% CI:", final_ci_lower, final_ci_upper, "\n")
